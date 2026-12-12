# ENCODE4 maturity measurement kernel v5 (preregistration dd82fc3, descriptive grade)
# v1-v4 fix chain: quote closure / reserved word break / BOM / OOM(sparse+serial rework)
# Parse-only; 4 tissues x 7 timepoints; nucleus-level rank_score (M2/M3 pipeline isomorph)
import os, time, tarfile, shutil, gzip
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
from scipy.io import mmread
from scipy import sparse

W = "/kaggle/working"; T = "/kaggle/tmp"
os.makedirs(f"{W}/out", exist_ok=True); os.makedirs(T, exist_ok=True)
LOG = open(f"{W}/out/kernel_log.txt", "w")
def log(m):
    s = f"[{time.strftime('%H:%M:%S')}] {m}"; print(s); LOG.write(s+"\n"); LOG.flush()

PANELS = {
    "Heart":        ['Myh6','Tnnt2','Tnni3','Tnnc1','Actc1','Mybpc3','Atp2a2','Ryr2','Pln','Tcap','Ldb3','Myom2'],
    "Gastrocnemius":['Myh1','Myh2','Myh4','Acta1','Tnnt3','Tnni2','Ckm','Atp2a1','Ryr1','Casq1','Tcap','Myom2','Ldb3','Myoz1'],
    "Cortex":       ['Syn1','Snap25','Stx1a','Syt1','Dlg4','Homer1','Grin1','Grin2a','Gria1','Gria2','Camk2a','Bdnf','Slc17a7','Gad1','Gad2','Gabra1'],
    "Hippocampus":  ['Syn1','Snap25','Stx1a','Syt1','Dlg4','Homer1','Grin1','Grin2a','Gria1','Gria2','Camk2a','Bdnf','Slc17a7','Gad1','Gad2','Gabra1'],
}
X_M = {"PND_04":0.133,"PND_10":0.333,"PND_14":0.467,"PND_25":0.833,"PND_36":1.2,"PNM_02":2.0,"PNM_18":18.0}
TISSUES = ["Heart","Gastrocnemius","Cortex","Hippocampus"]

META_URL = "https://raw.githubusercontent.com/erebboah/enc4_mouse_paper/main/snrna/ref/enc4_mouse_metadata_fixed.csv"
meta = pd.read_csv(META_URL)
df = meta[(meta.tissue.isin(TISSUES)) & (meta.technology == "Parse")].copy()
log(f"parse libs for 4 tissues: {len(df)} rows, {df.rna_file_accession.nunique()} unique bundles")
acc2rows = {a: g for a, g in df.groupby("rna_file_accession")}

def fetch_bundle(acc):
    p = f"{T}/{acc}.tar.gz"
    for attempt in range(3):
        try:
            r = requests.get(f"https://www.encodeproject.org/files/{acc}/?format=json", timeout=60)
            href = r.json()["href"]; sz = r.json()["file_size"]
            with requests.get(f"https://www.encodeproject.org{href}", stream=True, timeout=180) as resp:
                resp.raise_for_status()
                n = 0
                with open(p, "wb") as f:
                    for chunk in resp.iter_content(1 << 20):
                        f.write(chunk); n += len(chunk)
            if abs(n - sz) < 1024: return acc, p
        except Exception:
            if attempt == 2: return acc, None
            time.sleep(3)
    return acc, None

def process_bundle(acc, path):
    try:
        rows = acc2rows[acc]; r0 = rows.iloc[0]
        ex = f"{T}/ex_{acc}"; os.makedirs(ex, exist_ok=True)
        with tarfile.open(path, "r:gz") as tf: tf.extractall(ex)
        inner = None
        for root, dirs, files in os.walk(ex):
            if any(f.endswith(".mtx") or f.endswith(".mtx.gz") for f in files): inner = root; break
        if inner is None: return (acc, None)
        mtx = [f for f in os.listdir(inner) if f.endswith(".mtx") or f.endswith(".mtx.gz")][0]
        mat = mmread(os.path.join(inner, mtx))
        mat = sparse.csc_matrix(mat)
        feat = None
        for cand in ["features.tsv.gz","features.tsv","genes.tsv.gz","genes.tsv"]:
            fp = os.path.join(inner, cand)
            if os.path.exists(fp):
                op = gzip.open if cand.endswith(".gz") else open
                with op(fp, "rt") as fh: feat = [ln.rstrip("\n").split("\t")[1] for ln in fh]
                break
        if feat is None: return (acc, None)
        if mat.shape[0] != len(feat): mat = mat.T.tocsc()
        sums = np.asarray(mat.sum(axis=0)).ravel()
        sums = np.maximum(sums, 1.0)
        per_nnz = np.repeat(1e4 / sums, np.diff(mat.indptr))
        mat.data = np.log1p(mat.data * per_nnz).astype(np.float32)
        hi_rows = set()
        for i, g in enumerate(feat):
            if g in set(PANELS[r0["tissue"]]): hi_rows.add(i)
        ncol = mat.shape[1]
        scores = np.full(ncol, np.nan, dtype=np.float32)
        ip, dat, idx = mat.indptr, mat.data, mat.indices
        for j in range(ncol):
            lo, hi_ = ip[j], ip[j+1]
            vals = dat[lo:hi_]; rows_ = idx[lo:hi_]
            ndet = len(vals)
            if ndet == 0: continue
            order = np.argsort(vals, kind="stable")
            ranks_arr = np.empty(ndet, dtype=np.float32); ranks_arr[order] = np.arange(1, ndet+1, dtype=np.float32)
            mask = np.isin(rows_, list(hi_rows)) if hi_rows else np.zeros(ndet, bool)
            if mask.sum() >= 5: scores[j] = float(np.mean(ranks_arr[mask])) - (ndet+1)/2
        scores = scores[~np.isnan(scores)]
        shutil.rmtree(ex); os.remove(path)
        return (acc, scores)
    except Exception as e:
        log(f"ERR {acc}: {type(e).__name__}: {e}")
        try:
            shutil.rmtree(f"{T}/ex_{acc}", ignore_errors=True)
            if os.path.exists(path): os.remove(path)
        except Exception: pass
        return (acc, None)

accs = df.rna_file_accession.unique().tolist()
log(f"download {len(accs)} bundles (6 workers), process serially...")
results = []; failed = []
paths = {}
with ThreadPoolExecutor(6) as exx:
    futs = {exx.submit(fetch_bundle, a): a for a in accs}
    for fut in as_completed(futs):
        acc, p = fut.result()
        paths[acc] = p
log("downloads done; processing serially (sparse, low memory)...")
done = 0
for acc in accs:
    p = paths.get(acc)
    if p is None: failed.append(acc); continue
    acc2, scores = process_bundle(acc, p)
    if scores is None: failed.append(acc)
    else:
        r0 = acc2rows[acc].iloc[0]
        results.append({"acc": acc, "tissue": r0["tissue"], "tp": r0["timepoint"],
                        "rep": r0["rep"], "sex": r0["sex"], "sublib": r0["sublibrary_sample"], "scores": scores})
    done += 1
    if done % 50 == 0: log(f"  {done}/{len(accs)} processed, failed={len(failed)}, mem_ok")
log(f"done: {len(results)} bundles ok, {len(failed)} failed ({failed[:8]}...)")

if failed:
    pd.DataFrame({"acc": failed}).to_csv(f"{W}/out/failed_bundles.csv", index=False)
rows = []
for r in results:
    rows.append({"tissue": r["tissue"], "timepoint": r["tp"], "rep": r["rep"], "sex": r["sex"],
                 "sublibrary_sample": r["sublib"], "acc": r["acc"], "n_nuclei": len(r["scores"]),
                 "func_score_mean": float(np.mean(r["scores"]))})
pd.DataFrame(rows).to_csv(f"{W}/out/func_scores.csv", index=False)

agg = pd.DataFrame(rows).groupby(["tissue","timepoint"]).agg(
    n_bundles=("acc","count"), n_nuclei=("n_nuclei","sum"),
    tp_mean=("func_score_mean","mean")).reset_index()
agg["x"] = agg.timepoint.map(X_M)
agg.to_csv(f"{W}/out/tp_means.csv", index=False)

def fit_linear(x, y):
    A = np.vstack([np.ones_like(x), x]).T
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return b, A @ b

def fit_plateau(x, y, c):
    A = np.vstack([np.ones_like(x), np.minimum(x, c)]).T
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return b, A @ b

def bic(y, pred, k):
    n = len(y); ssr = float(np.sum((y - pred)**2))
    return n*np.log(max(ssr,1e-12)/n) + k*np.log(n)

plateau_rows = []
for tis in TISSUES:
    sub = agg[agg.tissue == tis].sort_values("x")
    x = sub.x.values; y = sub.tp_mean.values
    b1, p1 = fit_linear(x, y)
    best = (np.inf, None)
    for c in x[1:-1]:
        b2, p2 = fit_plateau(x, y, c)
        b_ = bic(y, p2, 3)
        if b_ < best[0]: best = (b_, c)
    dbic = best[0] - bic(y, p1, 2)
    slope_e1 = float(np.polyfit(x[:4], y[:4], 1)[0])
    plateau_rows.append({"tissue": tis, "dbic_2brk_vs_linear": round(dbic,2),
                         "break_months": best[1], "plateau_supported": bool(dbic <= -6),
                         "slope_PND4_PND25": round(slope_e1,1)})
pd.DataFrame(plateau_rows).to_csv(f"{W}/out/plateau_onset_point.csv", index=False)

rng = np.random.default_rng(20261212)
B = 500
by_tp = {}
for r in results: by_tp.setdefault((r["tissue"], r["tp"]), []).append(r["scores"])
boot_rows = []; t0 = time.time()
for bi in range(B):
    for tis in TISSUES:
        sub = agg[agg.tissue == tis].sort_values("x")
        ys = []
        for tp in sub.timepoint:
            arrs = by_tp[(tis, tp)]
            pooled = [rng.choice(a, size=min(len(a),3000), replace=True) for a in arrs]
            ys.append(float(np.mean(np.concatenate(pooled))))
        x = sub.x.values; y = np.array(ys)
        b1, p1 = fit_linear(x, y)
        best = (np.inf, None)
        for c in x[1:-1]:
            b2, p2 = fit_plateau(x, y, c)
            b_ = bic(y, p2, 3)
            if b_ < best[0]: best = (b_, c)
        dbic = best[0] - bic(y, p1, 2)
        slope = float(np.polyfit(x[:4], y[:4], 1)[0])
        boot_rows.append({"tissue": tis, "dbic": dbic, "brk": best[1], "slope": slope})
    if bi % 100 == 0: log(f"  bootstrap {bi}/{B} elapsed={time.time()-t0:.0f}s")
boot = pd.DataFrame(boot_rows)
summ = []
for tis in TISSUES:
    s = boot[boot.tissue == tis]
    summ.append({"tissue": tis,
        "dbic_boot_median": round(s.dbic.median(),2),
        "dbic_le_minus6_frac": round(float((s.dbic <= -6).mean()),2),
        "break_ci_lo": float(s["brk"].quantile(0.025)), "break_ci_hi": float(s["brk"].quantile(0.975)),
        "slope_ci_lo": round(s.slope.quantile(0.025),1), "slope_ci_hi": round(s.slope.quantile(0.975),1)})
pd.DataFrame(summ).to_csv(f"{W}/out/plateau_onset_ci.csv", index=False)

v = []
for s in summ:
    tis = s["tissue"]; ci = (s["break_ci_lo"], s["break_ci_hi"])
    if tis in ("Heart","Gastrocnemius"):
        e2 = "HIT" if (ci[0] >= 0.333 and ci[1] <= 2.0) else "MISS/NOT_ESTIMABLE"
        e3 = "NA"
    else:
        e3 = "HIT" if (ci[0] >= 0.467 and ci[1] <= 2.0) else "MISS/NOT_ESTIMABLE"
        e2 = "NA"
    v.append({"tissue": tis, "E2_heart_muscle": e2, "E3_brain": e3,
              "E1_slope_ci_excl0": bool(s["slope_ci_lo"] > 0)})
pd.DataFrame(v).to_csv(f"{W}/out/e1_e3_verdicts.csv", index=False)

log("E4 composite check: maturity measured points within [4,18] months:")
for tis in TISSUES:
    sub = agg[(agg.tissue==tis) & (agg.x>=4) & (agg.x<=18)]
    log(f"  {tis}: {len(sub)} points ({sub.timepoint.tolist()}) -> "
        + ("NOT ASSEMBLABLE (<3 joint points with phys anchor); recorded per CI discipline" if len(sub)<3 else "assemblable"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(8,5))
for tis in TISSUES:
    sub = agg[agg.tissue==tis].sort_values("x")
    ax.plot(sub.x, sub.tp_mean, marker="o", label=tis)
ax.set_xscale("log"); ax.set_xlabel("age (months, log)"); ax.set_ylabel("func rank_score (nucleus mean)")
ax.set_title("ENCODE4 maturity curves (Parse, descriptive, n=2 animals/timepoint)")
ax.legend(); fig.tight_layout(); fig.savefig(f"{W}/out/maturity_curves.png", dpi=150)
log("ALL DONE")
LOG.close()
