# U1 same-cohort scale-calibration sensitivity kernel (prereg docs/u1_calibration_prereg.md,
# commit dfcfd2f, frozen BEFORE this push; one-shot discipline; deviations registered in prereg 6).
# Scoring (v3, user-adjudicated 2026-12-16 after prereg sec 2 formula was found mathematically
# degenerate - mean of panel-internal ranks 1..k is identically (k+1)/2): DEPTH-NORMALIZED
# FRACTIONAL RANK score = mean(rank of detected panel genes among ALL detected genes of the
# nucleus) / ndet - 0.5, NaN if detected panel genes < 5. Midranks for ties; log1p-CP10K values;
# identical formula both sides. This is the frozen enc4_maturity score normalized by ndet - the
# preregistered calibration question (does depth normalization remove the cross-source scale
# jump) applied verbatim to the frozen statistic.
# S1: ENCODE4 within-cohort rescoring (Gastrocnemius/Cortex/Hippocampus), frozen criteria verbatim
#     (dBIC <= -6 kernel sign, breakpoint grid = internal timepoints, CI width ratio STRICT > 0.6 on
#     the candidate domain, edge-touch -> grid-censored/inestimable).
# S2: ENCODE4-cortex vs PanSci-brain same-scheme calibration - g1 detection depth reported as
#     CONTEXT ONLY (scheme-invariant data property, v24 already FAILed; NOT a branch criterion),
#     g2'/g3' gates with pansci-prereg sec 2 semantics, joint fit, source-stratified NUCLEAR-level
#     bootstrap on both sides (resolves v24 deviation 2 - enc nuclear scores computed in-kernel).
# PanSci skeleton verbatim from m8_pansci_obs_probe.py v24 (sparse obs + plate|RT full-key join);
# v3 additionally accumulates ALL entries of selected nuclei during the same single tar pass to
# compute exact per-nucleus panel midranks (per-plate buffered, memory-safe).
# Branch labels: a_calibration_robust / b_calibration_sensitive (prereg sec 3 S2); verdict changes
# explicitly out of scope - user adjudication only.
import gzip
import io
import json
import os
import subprocess
import sys
import tarfile
import time

import numpy as np
import pandas as pd
import requests
from concurrent.futures import ThreadPoolExecutor, as_completed
from scipy import sparse

OUT = "/kaggle/working"
os.makedirs(OUT, exist_ok=True)
LOG = open(f"{OUT}/kernel_log.txt", "w")
def log(*m):
    s = f"[{time.strftime('%H:%M:%S')}] " + " ".join(str(a) for a in m)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()

PASS_DBIC = -6.0
SEED = 20261215          # prereg sec 3 S1 (S2 uses the same seed for both strata, registered)
B = 500

# frozen panels - enc4_maturity_v1.py rows verbatim
PANELS = {
    "Gastrocnemius": ['Myh1','Myh2','Myh4','Acta1','Tnnt3','Tnni2','Ckm','Atp2a1','Ryr1','Casq1','Tcap','Myom2','Ldb3','Myoz1'],
    "Cortex":        ['Syn1','Snap25','Stx1a','Syt1','Dlg4','Homer1','Grin1','Grin2a','Gria1','Gria2','Camk2a','Bdnf','Slc17a7','Gad1','Gad2','Gabra1'],
    "Hippocampus":   ['Syn1','Snap25','Stx1a','Syt1','Dlg4','Homer1','Grin1','Grin2a','Gria1','Gria2','Camk2a','Bdnf','Slc17a7','Gad1','Gad2','Gabra1'],
}
SYNAPTIC16 = PANELS["Cortex"]
X_M = {"PND_04": 0.133, "PND_10": 0.333, "PND_14": 0.467, "PND_25": 0.833,
       "PND_36": 1.2, "PNM_02": 2.0, "PNM_18": 18.0}
TISSUES_U1 = ["Gastrocnemius", "Cortex", "Hippocampus"]

# frozen ENCODE4 artifact (full-transcriptome rank caliber) for descriptive comparison only -
# results/m6_radar/encode4_maturity/{plateau_onset_point,plateau_onset_ci}.csv
FROZEN_POINT = {"Gastrocnemius": (-12.9, 0.833, True), "Cortex": (-0.34, 1.2, False),
                "Hippocampus": (1.36, 0.467, False)}
FROZEN_CI = {"Gastrocnemius": (-9.43, 1.0, 0.833, 2.0), "Cortex": (1.19, 0.0, 0.333, 1.2),
             "Hippocampus": (3.71, 0.0, 0.467, 2.0)}

# ------------------------------------------------------------- shared fit (v24 verbatim)
def fit_dbic(x, y):
    n = len(x)
    Xm = np.vstack([np.ones_like(x), x]).T
    p = Xm @ np.linalg.lstsq(Xm, y, rcond=None)[0]
    b_lin = n * np.log(max(float(((y - p) ** 2).sum()), 1e-12) / n) + 2 * np.log(n)
    best = (np.inf, None)
    for c in np.unique(x)[1:-1]:
        Xb = np.vstack([np.ones_like(x), np.minimum(x, c)]).T
        p2 = Xb @ np.linalg.lstsq(Xb, y, rcond=None)[0]
        b2 = n * np.log(max(float(((y - p2) ** 2).sum()), 1e-12) / n) + 3 * np.log(n)
        if b2 < best[0]:
            best = (b2, float(c))
    return best[0] - b_lin, best[1]

def fractional_rank_score(vals, panel_mask):
    """Depth-normalized fractional rank score (v3, user-adjudicated 2026-12-16).

    vals: 1-D array of ALL detected-gene values of one nucleus (>0, log1p-CP10K, len = ndet).
    panel_mask: boolean mask over vals marking detected panel genes.
    score = mean(midrank of detected panel genes among all ndet) / ndet - 0.5; NaN if panel k < 5.
    """
    ndet = len(vals)
    if ndet == 0:
        return np.nan, 0
    k = int(panel_mask.sum())
    if k < 5:
        return np.nan, k
    order = np.argsort(vals, kind="stable")
    ranks = np.empty(ndet, dtype=np.float64)
    ranks[order] = np.arange(1, ndet + 1, dtype=np.float64)
    sv = vals[order]
    # ties -> midranks: for each entry, (1 + #below + #above_and_equal) / 2 = #below + (#ties+1)/2
    lo = np.searchsorted(sv, sv, side="left")
    hi = np.searchsorted(sv, sv, side="right")
    mid = lo + (hi - lo + 1) / 2.0
    return float(np.mean(mid[panel_mask])) / ndet - 0.5, k

# =============================================================================
# PART A - ENCODE4 side (enc4_maturity_v1 skeleton, panel-internal rescoring)
# =============================================================================
META_URL = "https://raw.githubusercontent.com/erebboah/enc4_mouse_paper/main/snrna/ref/enc4_mouse_metadata_fixed.csv"
T = "/kaggle/tmp"
os.makedirs(T, exist_ok=True)
meta = pd.read_csv(META_URL)
df = meta[(meta.tissue.isin(TISSUES_U1)) & (meta.technology == "Parse")].copy()
log(f"parse libs for {len(TISSUES_U1)} tissues: {len(df)} rows, {df.rna_file_accession.nunique()} unique bundles")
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
            if abs(n - sz) < 1024:
                return acc, p
        except Exception:
            if attempt == 2:
                return acc, None
            time.sleep(3)
    return acc, None

from scipy.io import mmread  # noqa: E402
import shutil  # noqa: E402

def process_bundle(acc, path):
    try:
        rows = acc2rows[acc]; r0 = rows.iloc[0]
        tissue = r0["tissue"]
        ex = f"{T}/ex_{acc}"; os.makedirs(ex, exist_ok=True)
        with tarfile.open(path, "r:gz") as tf:
            tf.extractall(ex)
        inner = None
        for root, dirs, files in os.walk(ex):
            if any(f.endswith(".mtx") or f.endswith(".mtx.gz") for f in files):
                inner = root; break
        if inner is None:
            return (acc, None)
        mtx = [f for f in os.listdir(inner) if f.endswith(".mtx") or f.endswith(".mtx.gz")][0]
        mat = mmread(os.path.join(inner, mtx))
        mat = sparse.csc_matrix(mat)
        feat = None
        for cand in ["features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"]:
            fp = os.path.join(inner, cand)
            if os.path.exists(fp):
                op = gzip.open if cand.endswith(".gz") else open
                with op(fp, "rt") as fh:
                    feat = [ln.rstrip("\n").split("\t")[1] for ln in fh]
                break
        if feat is None:
            return (acc, None)
        if mat.shape[0] != len(feat):
            mat = mat.T.tocsc()
        sums = np.asarray(mat.sum(axis=0)).ravel()
        sums = np.maximum(sums, 1.0)
        per_nnz = np.repeat(1e4 / sums, np.diff(mat.indptr))
        mat.data = np.log1p(mat.data * per_nnz).astype(np.float32)
        panel_set = set(PANELS[tissue])
        hi_arr = np.array([i for i, g in enumerate(feat) if g in panel_set], dtype=np.int64)
        ncol = mat.shape[1]
        scores = np.full(ncol, np.nan, dtype=np.float32)
        kdet = np.zeros(ncol, dtype=np.int32)
        ip, dat, idx = mat.indptr, mat.data, mat.indices
        for j in range(ncol):
            lo, hi_ = ip[j], ip[j + 1]
            vals = dat[lo:hi_]; rows_ = idx[lo:hi_]
            m = np.isin(rows_, hi_arr) & (vals > 0)
            k = int(m.sum())
            kdet[j] = k
            good = vals > 0
            if good.sum():
                sc, _ = fractional_rank_score(vals[good].astype(np.float64), m[good])
                if np.isfinite(sc):
                    scores[j] = sc
        fin = scores[np.isfinite(scores)]
        shutil.rmtree(ex); os.remove(path)
        return (acc, {"scores": fin, "n_nuclei": int(len(fin)),
                      "k_mean": float(kdet[kdet > 0].mean()) if (kdet > 0).any() else 0.0,
                      "k_median": float(np.median(kdet[kdet > 0])) if (kdet > 0).any() else 0.0})
    except Exception as e:
        log(f"ERR {acc}: {type(e).__name__}: {e}")
        try:
            shutil.rmtree(f"{T}/ex_{acc}", ignore_errors=True)
            if os.path.exists(path):
                os.remove(path)
        except Exception:
            pass
        return (acc, None)

accs = df.rna_file_accession.unique().tolist()
log(f"download {len(accs)} bundles (6 workers), process serially...")
paths = {}
with ThreadPoolExecutor(6) as exx:
    futs = {exx.submit(fetch_bundle, a): a for a in accs}
    for fut in as_completed(futs):
        acc, p = fut.result()
        paths[acc] = p
log("downloads done; processing serially...")
results = []; failed = []
done = 0
for acc in accs:
    p = paths.get(acc)
    if p is None:
        failed.append(acc); continue
    acc2, res = process_bundle(acc, p)
    if res is None:
        failed.append(acc)
    else:
        r0 = acc2rows[acc].iloc[0]
        results.append({"acc": acc, "tissue": r0["tissue"], "tp": r0["timepoint"],
                        "rep": r0["rep"], "sex": r0["sex"], "sublib": r0["sublibrary_sample"],
                        **res})
    done += 1
    if done % 100 == 0:
        log(f"  {done}/{len(accs)} processed, failed={len(failed)}")
log(f"ENCODE4 done: {len(results)} bundles ok, {len(failed)} failed ({failed[:8]}...)")
if failed:
    pd.DataFrame({"acc": failed}).to_csv(f"{OUT}/enc4_failed_bundles.csv", index=False)

enc_rows = [{"tissue": r["tissue"], "timepoint": r["tp"], "rep": r["rep"], "sex": r["sex"],
             "sublibrary_sample": r["sublib"], "acc": r["acc"], "n_nuclei": r["n_nuclei"],
             "k_mean": round(r["k_mean"], 2), "k_median": r["k_median"],
             "panelrank_score_mean": float(np.mean(r["scores"])) if r["n_nuclei"] else np.nan}
            for r in results]
enc_bundles = pd.DataFrame(enc_rows)
enc_bundles.to_csv(f"{OUT}/enc4_panelrank_bundle_means.csv", index=False)
log(f"panel-detected k per tissue: " +
    str({t: (round(float(enc_bundles[enc_bundles.tissue == t].k_mean.mean()), 2)) for t in TISSUES_U1}))

# ------------------------------------------------- S1: within-cohort ENCODE4 verdicts
enc_by_tp = {}
for r in results:
    enc_by_tp.setdefault((r["tissue"], r["tp"]), []).append(r["scores"])

def curve_points(res_list, tissue, sex=None):
    sel = [r for r in res_list if r["tissue"] == tissue and (sex is None or r["sex"] == sex)]
    tp_means = {}
    for r in sel:
        tp_means.setdefault(r["tp"], []).append(float(np.mean(r["scores"])) if r["n_nuclei"] else np.nan)
    tps = sorted(tp_means, key=lambda t: X_M[t])
    x = np.array([X_M[t] for t in tps])
    y = np.array([float(np.mean(tp_means[t])) for t in tps])
    return x, y

def ci_rules(boot_brk, x):
    lo, hi = np.nanpercentile(boot_brk, [2.5, 97.5])
    cand = np.unique(x)[1:-1]
    span = float(cand.max() - cand.min())
    wr = float((hi - lo) / span)
    touch = bool(hi >= cand.max() - 1e-9 or lo <= cand.min() + 1e-9)
    return {"brk_ci_lo": float(lo), "brk_ci_hi": float(hi), "cand_span": span,
            "ci_width_over_span": wr, "touch_edge": touch,
            "inestimable": bool(wr > 0.6 or touch),
            "censored": bool(touch)}

s1_rows = []; s1_ci_rows = []
rng = np.random.default_rng(SEED)
for tis in TISSUES_U1:
    x, y = curve_points(results, tis)
    db, brk = fit_dbic(x, y)
    tps_t = sorted({r["tp"] for r in results if r["tissue"] == tis}, key=lambda t: X_M[t])
    bd, bb = [], []
    for _ in range(B):
        ys = []
        for tp in tps_t:
            arrs = enc_by_tp.get((tis, tp))
            if not arrs:
                continue
            pooled = [float(np.mean(rng.choice(a, size=len(a), replace=True))) for a in arrs]
            ys.append(float(np.mean(pooled)))
        if len(ys) != len(x):
            continue
        d_, b_ = fit_dbic(x, np.array(ys))
        bd.append(d_); bb.append(b_)
    bd = np.array(bd); bb = np.array(bb, dtype=float)
    rules = ci_rules(bb, x)
    s1_rows.append({"tissue": tis, "scoring": "fractional_rank",
                    "dbic_full": round(float(db), 2), "break_full": brk,
                    "plateau_supported": bool(db <= PASS_DBIC),
                    "bootstrap_pass_frac": round(float(np.mean(bd <= PASS_DBIC)), 3),
                    "boot_dbic_median": round(float(np.median(bd)), 2),
                    "frozen_dbic": FROZEN_POINT[tis][0], "frozen_break": FROZEN_POINT[tis][1],
                    "frozen_supported": FROZEN_POINT[tis][2],
                    "verdict_flip_vs_frozen": bool((db <= PASS_DBIC) != FROZEN_POINT[tis][2])})
    s1_ci_rows.append({"tissue": tis, **rules,
                       "boot_pass_frac": round(float(np.mean(bd <= PASS_DBIC)), 3),
                       "frozen_ci_lo": FROZEN_CI[tis][2], "frozen_ci_hi": FROZEN_CI[tis][3],
                       "frozen_boot_pass_frac": FROZEN_CI[tis][1]})
    log(f"S1 {tis}: dbic={db:.2f} brk={brk} pass={db <= PASS_DBIC} "
        f"pass_frac={np.mean(bd <= PASS_DBIC):.2f} CI=[{rules['brk_ci_lo']:.3f},{rules['brk_ci_hi']:.3f}] "
        f"wr={rules['ci_width_over_span']:.3f} touch={rules['touch_edge']} "
        f"| frozen dbic={FROZEN_POINT[tis][0]} brk={FROZEN_POINT[tis][1]}")
pd.DataFrame(s1_rows).to_csv(f"{OUT}/enc4_panelrank_verdicts.csv", index=False)
pd.DataFrame(s1_ci_rows).to_csv(f"{OUT}/enc4_panelrank_ci.csv", index=False)

# S1 determinism self-check vs v3 archived run (same code path, fixed seed; v3 artifacts
# results/u1_calibration/v3_s1_valid/) - any mismatch is registered, not silently ignored
V3_S1 = {"Gastrocnemius": (4.28, 2.0, 0.0, 2.0, 2.0),
         "Cortex": (-19.33, 0.333, 1.0, 0.333, 0.467),
         "Hippocampus": (-13.45, 0.833, 0.824, 0.833, 1.2)}
for row, crow in zip(s1_rows, s1_ci_rows):
    exp = V3_S1[row["tissue"]]
    got = (row["dbic_full"], row["break_full"], row["bootstrap_pass_frac"],
           crow["brk_ci_lo"], crow["brk_ci_hi"])
    okv = (abs(got[0] - exp[0]) < 0.01 and abs(got[1] - exp[1]) < 1e-9
           and abs(got[2] - exp[2]) < 0.005 and abs(got[3] - exp[3]) < 1e-9
           and abs(got[4] - exp[4]) < 1e-9)
    log("S1 determinism check vs v3:", row["tissue"], "MATCH" if okv else f"MISMATCH got={got} exp={exp}")

# =============================================================================
# PART B - PanSci side (m8_pansci_obs_probe.py v24 skeleton verbatim)
# =============================================================================
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247719/suppl/"
       "GSE247719%5F20240213%5FPanSci%5Fall%5Fcells%5Fadata%2Eh5ad%2Egz")
H5 = "/tmp/pansci_sparse.h5"
TOTAL = 162539845755
HEAD_N = 5 * 1024**3
TAIL_N = 15 * 1024**3
KEEP = [(0, HEAD_N), (TOTAL - TAIL_N, TOTAL)]
OBS_ADDR = 162539845059
PANSCI_AGES = [3, 6, 21]
TAR = "/tmp/pansci_raw.tar"

def write_blocker(msg, extra=None):
    log(f"BLOCKER: {msg}")
    row = {"blocker": msg}
    if extra:
        row.update(extra)
    pd.DataFrame([row]).to_csv(f"{OUT}/calib_blocker.csv", index=False)
    with open(f"{OUT}/calib_report.md", "w") as f:
        f.write("# U1 calibration report\n\nBLOCKER - %s\n" % msg)
    sys.exit(0)

log("creating sparse file (logical %d GB)..." % (TOTAL // 1024**3))
with open(H5, "wb") as f:
    f.truncate(TOTAL)
log(f"on-disk size: {round(os.path.getsize(H5) / 1e9, 2)} GB (sparse)")
log("single-pass curl|zcat sparse write...")
p1 = subprocess.Popen(["curl", "-sS", "-L", URL], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
p2 = subprocess.Popen(["zcat"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
written = skipped = 0
pos = 0
CH = 1 << 23
with open(H5, "r+b") as fout:
    ki = 0
    while True:
        chunk = p2.stdout.read(CH)
        if not chunk:
            break
        end = pos + len(chunk)
        if ki < len(KEEP):
            ks, ke = KEEP[ki]
            if end <= ks:
                skipped += len(chunk)
            else:
                s = max(pos, ks)
                e = min(end, ke)
                if e > s:
                    fout.seek(s)
                    fout.write(chunk[s - pos:e - pos])
                    written += e - s
                if end >= ke:
                    ki += 1
                    log(f"window done: {ks // 1024**3} - {ke // 1024**3} GB")
        pos = end
        if pos % (20 * 1024**3) < CH:
            log(f"stream pos GB: {round(pos / 1e9, 1)} written GB: {round(written / 1e9, 2)}")
p1.kill(); p2.kill()
log(f"total stream GB: {round(pos / 1e9, 1)} | written GB: {round(written / 1e9, 2)}")
if pos < TOTAL - (50 * 1024**3):
    write_blocker("stream ended far short of expected EOF", {"pos": pos})
with open(H5, "rb") as f:
    sig = f.read(8)
if sig[:4] != b"\x89HDF":
    write_blocker("superblock signature missing in head window")

import h5py  # noqa: E402
f = h5py.File(H5, "r")
try:
    log("root keys:", list(f.keys()))
    obs = f["obs"]
    keys = list(obs.keys())
    log("obs columns:", keys)
    recs = {}
    for k in keys:
        g = obs[k]
        if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]]
            codes = g["codes"][:]
            recs[k] = [cats[int(c)] if c >= 0 else None for c in codes]
        else:
            try:
                recs[k] = g[:]
            except Exception as e:  # noqa: BLE001
                log(f"col unreadable: {k} {e!r}")
    idx = None
    if "_index" in obs:
        idx = [c.decode() if isinstance(c, bytes) else str(c) for c in obs["_index"][:]]
    dfobs = pd.DataFrame(recs, index=idx)
    log("obs shape:", dfobs.shape)
except Exception as e:  # noqa: BLE001
    write_blocker("obs read failed", {"err": repr(e)})
finally:
    f.close()

def _clean(v):
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, str) and v.startswith("b'") and v.endswith("'"):
        return v[2:-1]
    return str(v)

obs = dfobs
obs["sample_c"] = obs["sample"].map(_clean)
obs_plate = obs["sample_c"].str.split(".").str[0].str.split("_").str[-1].str.strip()
obs["bc"] = obs["sample_c"].str.split(".").str[-1].str.strip()
obs["pkey"] = obs_plate + "|" + obs["bc"]
brain_wt = obs[(obs.Organ_name == "Brain") & (obs.Genotype == "WT")]
log("Brain WT cells in merged obs:", len(brain_wt))
log("Age_group values:", sorted(brain_wt.Age_group.unique().tolist()))
log("join diagnostics: unique RT:", int(brain_wt.bc.nunique()),
    "unique plate|RT:", int(brain_wt.pkey.nunique()))
brain_wt = brain_wt.copy()
brain_wt["age_m"] = pd.to_numeric(brain_wt.Age_group.str.extract(r"(\d+)")[0], errors="coerce")
brain_wt = brain_wt[brain_wt.age_m.isin(PANSCI_AGES)]
n_conflict = int((brain_wt.groupby("pkey").age_m.nunique() > 1).sum())
log("pkey age conflicts:", n_conflict)
pkey2age = dict(zip(brain_wt.pkey, brain_wt.age_m))
pkey2sex = dict(zip(brain_wt.pkey, brain_wt.Gender))
log("Brain WT cells at target ages:", len(brain_wt), "| unique pkey:", len(pkey2age))
brain_wt = brain_wt.copy()
del dfobs, obs, recs, idx, keys
import gc; gc.collect()

def fetch_tar():
    url_tar = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212606/suppl/"
               "GSE212606%5FRAW%2Etar")
    for attempt in range(3):
        if os.path.exists(TAR) and os.path.getsize(TAR) > 13e9:
            try:
                tarfile.open(TAR, "r|*").close()
                return
            except Exception as e:  # noqa: BLE001
                log("tar corrupt (attempt %d): %r - redownloading" % (attempt, e))
                os.remove(TAR)
        subprocess.run(["wget", "-q", "-O", TAR, url_tar], check=True, timeout=7200)
        log("tar size GB:", round(os.path.getsize(TAR) / 1e9, 2))
    raise RuntimeError("tar download failed after retries")

fetch_tar()
cell_annot = gene_annot = None
tf = tarfile.open(TAR, "r|*")
for m in tf:
    name = m.name.split("/")[-1]
    fo = tf.extractfile(m)
    w = gzip.open(fo, "rb") if name.endswith(".gz") else fo
    if "_RNA_cell_annotation" in name:
        cell_annot = pd.read_csv(io.TextIOWrapper(w, "utf-8"))
        log("annotation:", cell_annot.shape, list(cell_annot.columns))
    elif "_RNA_gene_annotation" in name:
        gene_annot = pd.read_csv(io.TextIOWrapper(w, "utf-8"))
        log("gene_annot:", gene_annot.shape)
tf.close()
if cell_annot is None or gene_annot is None:
    write_blocker("annotation members missing (matching failed)",
                  {"cell_annot": cell_annot is not None, "gene_annot": gene_annot is not None})

ann_s = cell_annot["sample"].astype(str)
ann_plate = ann_s.str.split(".").str[0].str.split("_").str[-1].str.strip()
cell_annot["bc"] = ann_s.str.split(".").str[-1].str.strip()
cell_annot["pkey"] = ann_plate + "|" + cell_annot["bc"]
cell_annot["age_m"] = cell_annot.pkey.map(pkey2age)
cell_annot["sex_m"] = cell_annot.pkey.map(pkey2sex)
n_join = int(cell_annot.age_m.notna().sum())
log("annotation cells joined (plate|RT key):", n_join, "of", len(cell_annot))
if n_join < 100000:
    write_blocker("barcode join covers <100k nuclei", {"joined": n_join})
sel_all = cell_annot[cell_annot.age_m.notna()]
sex_agree = float((sel_all.Sex.astype(str).str[0].str.upper()
                   == sel_all.sex_m.astype(str).str[0].str.upper()).mean())
log("Sex cross-validation (annotation.Sex vs obs Gender): %.4f" % sex_agree)
if sex_agree < 0.90:
    write_blocker("join sex cross-validation failed", {"agreement": sex_agree})

det_col = "Gene_count" if "Gene_count" in cell_annot.columns else None
sel = cell_annot[cell_annot.age_m.notna()].copy()
sel_idx = sel.index.values
sel_age = sel.age_m.values
sel_det = pd.to_numeric(sel[det_col], errors="coerce").values
sel_sex = sel.sex_m.values
n_sel = len(sel)
sk = sel["PCR_sample_name"].astype(str)
sk_src = "PCR_sample_name"
if sk.nunique() >= n_sel / 10:
    sk = sel["pkey"].astype(str).str.split("|").str[0]
    sk_src = "plate"
sel["sk"] = sk
log("kept nuclei:", n_sel, "| per-age:", {str(a): int((sel_age == a).sum()) for a in PANSCI_AGES},
    "| sample key:", sk_src, "| samples per age:",
    {str(a): int(sel.sk[sel_age == a].nunique()) for a in PANSCI_AGES})

sym_col = next((c for c in gene_annot.columns if "short_name" in str(c).lower()), gene_annot.columns[-1])
panel_row_map = {}
_seen_sym = set()
for i, s in enumerate(gene_annot[sym_col].astype(str)):
    if s in SYNAPTIC16 and s not in _seen_sym:
        _seen_sym.add(s)
        panel_row_map[i + 1] = SYNAPTIC16.index(s)   # MM row (1-based) -> panel index
log("target rows:", {k: SYNAPTIC16[v] for k, v in panel_row_map.items()})
panel_rows0 = np.array(sorted(panel_row_map.keys()), dtype=np.int64) - 1

# single MatrixMarket scan (v4) - PER-FILE column mapping + STREAMING per-cell scoring.
# v3 defects fixed here (prereg sec 6 deviation 3): (a) v3 buffered all entries of a whole MM
# file -> OOM-killed at ~1.2B lines; (b) v3 mapped MM columns to annotation rows with one GLOBAL
# colmap, but each per-sample MM file numbers its columns 1..n_cols internally - the correct
# mapping is the file sample's annotation block plus the file-internal offset. v4 validations:
# annotation block contiguous AND length == MM header n_cols; header n_rows == gene_annot rows;
# per-column matrix nnz vs annotation Gene_count agreement (blocker < 0.85); column-major guard.
pos_by_ann = np.full(len(cell_annot), -1, dtype=np.int64)
pos_by_ann[sel_idx] = np.arange(n_sel)
ann_pcrs = cell_annot["PCR_sample_name"].astype(str).values
ann_gc = pd.to_numeric(cell_annot["Gene_count"], errors="coerce").values
del cell_annot, sel_all
import gc; gc.collect()
pset = set(int(r) for r in panel_rows0)
sc_pansci = np.full(n_sel, np.nan, dtype=np.float64)
kdet_p = np.zeros(n_sel, dtype=np.int32)
cnt = {"mm": 0, "compared": 0, "mismatch": 0, "files": 0}
tf = tarfile.open(TAR, "r|*")
for m in tf:
    name = m.name.split("/")[-1]
    if "_RNA_gene_count" not in name:
        continue
    fsample = name.split("_RNA_gene_count")[0]
    fo = tf.extractfile(m)
    w = gzip.open(fo, "rb") if name.endswith(".gz") else fo
    rows_of_sample = np.where(ann_pcrs == fsample)[0]
    if len(rows_of_sample) == 0:
        write_blocker("MM file sample has no annotation block", {"file": name})
    if rows_of_sample.max() - rows_of_sample.min() + 1 != len(rows_of_sample):
        write_blocker("annotation block not contiguous for MM file sample", {"file": name})
    colmap_local = pos_by_ann[rows_of_sample]     # MM col c (1-based) -> pos (or -1)
    gc_local = ann_gc[rows_of_sample]
    seen = set()
    state = {"cur": -1, "vals": [], "pans": []}

    def flush(c, colmap_local=colmap_local, gc_local=gc_local, state=state):
        vals = state["vals"]; pans = state["pans"]
        state["vals"] = []; state["pans"] = []
        if c < 0 or c > len(colmap_local) or not vals:
            return
        pos = int(colmap_local[c - 1])
        if pos < 0:
            return
        arr = np.asarray(vals, dtype=np.float64)
        pan = np.asarray(pans, dtype=bool)
        ndet = len(arr)
        k = int(pan.sum())
        kdet_p[pos] = k
        gcv = gc_local[c - 1]
        if not np.isnan(gcv):
            cnt["compared"] += 1
            if int(gcv) != ndet:
                cnt["mismatch"] += 1
        if k < 5:
            return
        order = np.argsort(arr, kind="stable")
        sv = arr[order]
        lo_ = np.searchsorted(sv, sv, side="left")
        hi_ = np.searchsorted(sv, sv, side="right")
        mid = lo_ + (hi_ - lo_ + 1) / 2.0
        sc_pansci[pos] = float(np.mean(mid[pan])) / ndet - 0.5

    first = True
    for raw in io.TextIOWrapper(w, "utf-8"):
        if raw.startswith("%"):
            continue
        cnt["mm"] += 1
        a = raw.split()
        if first:
            first = False
            if len(a) != 3 or int(a[0]) != len(gene_annot):
                write_blocker("MM header rows mismatch vs gene_annot", {"file": name, "header": a})
            if int(a[1]) != len(rows_of_sample):
                write_blocker("MM header n_cols != annotation block length",
                              {"file": name, "n_cols": int(a[1]), "block": len(rows_of_sample)})
            continue
        if len(a) < 3:
            continue
        c = int(a[1])
        if c != state["cur"]:
            if state["cur"] in seen:
                write_blocker("MM not column-major; streaming per-cell invalid",
                              {"file": name, "col": state["cur"]})
            seen.add(state["cur"])
            flush(state["cur"])
            state["cur"] = c
        v = float(a[2])
        if v > 0 and colmap_local[c - 1] >= 0:
            state["vals"].append(v)
            state["pans"].append((int(a[0]) - 1) in pset)
        if cnt["mm"] % 50000000 == 0:
            log("mm lines:", cnt["mm"])
    flush(state["cur"])
    cnt["files"] += 1
    if cnt["files"] % 50 == 0:
        log(f"gene_count files processed: {cnt['files']} | mm lines: {cnt['mm']} | "
            f"scored so far: {int(np.isfinite(sc_pansci).sum())}")
tf.close()
log("total mm lines:", cnt["mm"], "| gene_count files:", cnt["files"])
mm_agree = 1.0 - cnt["mismatch"] / cnt["compared"] if cnt["compared"] else float("nan")
log("matrix nnz vs annotation Gene_count per-column agreement:", round(mm_agree, 6),
    f"(compared {cnt['compared']}, mismatched {cnt['mismatch']})")
if cnt["compared"] > 1000 and mm_agree < 0.85:
    write_blocker("per-column nnz vs Gene_count agreement too low - column mapping suspect",
                  {"agreement": mm_agree})
log("panel-entry nuclei scored:", int(np.isfinite(sc_pansci).sum()), "of", n_sel)
mm_ok = np.isfinite(sc_pansci)
log("PanSci fractional-rank score mean/median/n:", float(np.nanmean(sc_pansci)),
    float(np.nanmedian(sc_pansci)), int(np.isfinite(sc_pansci).sum()))
log("PanSci panel-detected k median:", float(np.median(kdet_p[kdet_p > 0])) if (kdet_p > 0).any() else 0)
log("PanSci ndet (annotation Gene_count) median:", float(np.nanmedian(ann_gc[mm_ok])) if mm_ok.any() else float("nan"))

sel["score"] = sc_pansci
ok_cells = sel[np.isfinite(sel.score)]
g = ok_cells.groupby(["age_m", "sk"]).agg(v=("score", "mean"), sex=("sex_m", "first")).reset_index()
pan_by_age = g.groupby("age_m").v.mean()
log("PanSci per-sample means n:", len(g), "| sample-mean age points:",
    {str(a): float(pan_by_age.get(a, np.nan)) for a in PANSCI_AGES})

# ------------------------------------------------- S2: cross-source same-scheme calibration
enc_cx = [r for r in results if r["tissue"] == "Cortex"]
enc_sample = enc_bundles[enc_bundles.tissue == "Cortex"]
enc_x6 = np.array([X_M[t] for t in sorted(enc_sample.timepoint.unique(), key=lambda t: X_M[t])])
enc_tp_means = enc_sample.groupby("timepoint").panelrank_score_mean.mean()
enc_y6 = enc_tp_means.reindex(sorted(enc_sample.timepoint.unique(), key=lambda t: X_M[t])).values
enc_bmean = enc_sample.panelrank_score_mean.values

det_med = float(np.nanmedian(sel_det))
g1_ctx = {"pansci_median_ndet": det_med, "threshold": 1500.0,
          "v24_verdict": "FAIL (scheme-invariant data property; context only - not a branch criterion)",
          "pass": bool(det_med >= 1500.0)}

med_p = float(np.median(g.v.values)); med_e = float(np.median(enc_bmean))
pooled = np.concatenate([g.v.values, enc_bmean])
span2 = float(pooled.max() - pooled.min())
g2p = {"median_pansci_samplemeans": med_p, "median_enc4_bundlemeans": med_e,
       "abs_median_diff": abs(med_p - med_e), "span": span2,
       "pass": bool(abs(med_p - med_e) <= span2)}

v3 = float(pan_by_age.get(3.0, np.nan)); enc2 = float(enc_y6[-1])
enc_steps = np.abs(np.diff(enc_y6))
pan_y3 = pan_by_age.reindex(PANSCI_AGES).values
pan_steps = np.abs(np.diff(pan_y3))
max_step = float(np.nanmax(np.concatenate([enc_steps, pan_steps])))
seam = abs(v3 - enc2)
g3p = {"v_enc4_2mo_panelrank": enc2, "v_pansci_3mo_panelrank": v3, "seam_abs": seam,
       "max_internal_step": max_step, "threshold_3x": 3 * max_step,
       "pass": bool(seam <= 3 * max_step and np.isfinite(v3))}
gates = {"g1_detection_depth_context": g1_ctx, "g2_fractional_rank_occupancy": g2p,
         "g3_seam_jump": g3p}
all_pass = bool(g2p["pass"] and g3p["pass"] and np.isfinite(v3))
log("STEP0 (g1 context-only):", json.dumps(gates, default=str))
pd.DataFrame([{"gate": k, "detail": json.dumps(v, default=str)} for k, v in gates.items()]
             ).to_csv(f"{OUT}/calib_gates_pansci.csv", index=False)

j_x = np.concatenate([enc_x6, np.array(PANSCI_AGES, dtype=float)])
j_y = np.concatenate([enc_y6, pan_y3])
db_full, brk_full = fit_dbic(j_x, j_y)
ok_full = bool(db_full <= PASS_DBIC)
log("joint fit: dbic=%.2f break=%s pass=%s" % (db_full, brk_full, ok_full))

# per-sex curves (point fits, report-only)
sex_fits = {}
enc_sex_vals = sorted(enc_sample.sex.unique())
for sx in enc_sex_vals:
    e_s = enc_sample[enc_sample.sex == sx]
    if len(e_s) == 0:
        continue
    tps_s = sorted(e_s.timepoint.unique(), key=lambda t: X_M[t])
    y_e = e_s.groupby("timepoint").panelrank_score_mean.mean().reindex(tps_s).values
    x_e = np.array([X_M[t] for t in tps_s])
    pan_sx = next((s for s in pd.unique(g.sex) if str(s).upper().startswith(sx)), None)
    if pan_sx is None or len(g[g.sex == pan_sx]) < 3:
        sex_fits[sx] = {"skipped": "insufficient pansci samples"}
        continue
    g_s = g[g.sex == pan_sx]
    y_p = g_s.groupby("age_m").v.mean().reindex(PANSCI_AGES).values
    db_s, brk_s = fit_dbic(np.concatenate([x_e, np.array(PANSCI_AGES, dtype=float)]),
                           np.concatenate([y_e, y_p]))
    sex_fits[sx] = {"dbic": float(db_s), "break": brk_s, "pass": bool(db_s <= PASS_DBIC)}
    log("sex fit %s: dbic=%.2f break=%s pass=%s" % (sx, db_s, brk_s, db_s <= PASS_DBIC))

# source-stratified NUCLEAR-level bootstrap (enc within bundle, pansci within (age, sample))
gidx = ok_cells.groupby(["age_m", "sk"]).indices
gkeys = list(gidx.keys())
scores_all = ok_cells.score.values
enc_cx_bundles = {}
for r in enc_cx:
    enc_cx_bundles.setdefault(r["tp"], []).append(r["scores"])
enc_tps_sorted = sorted(enc_cx_bundles.keys(), key=lambda t: X_M[t])
bd, bb = [], []
for _ in range(B):
    e_y = []
    for tp in enc_tps_sorted:
        arrs = enc_cx_bundles[tp]
        e_y.append(float(np.mean([float(np.mean(rng.choice(a, size=len(a), replace=True)))
                                   for a in arrs])))
    acc = {a: [] for a in PANSCI_AGES}
    for k in gkeys:
        idxs = gidx[k]
        m_ = float(scores_all[idxs[rng.choice(len(idxs), len(idxs), replace=True)]].mean())
        acc[k[0]].append(m_)
    p_y = np.array([float(np.mean(acc[a])) for a in PANSCI_AGES])
    db, brk = fit_dbic(j_x, np.concatenate([np.array(e_y), p_y]))
    bd.append(db); bb.append(brk)
bd = np.array(bd); bb = np.array(bb, dtype=float)
pass_frac = float(np.mean(bd <= PASS_DBIC))
cand = np.unique(j_x)[1:-1]
cand_span = float(cand.max() - cand.min())
lo, hi = np.nanpercentile(bb, [2.5, 97.5])
wr = float((hi - lo) / cand_span)
touch = bool(hi >= cand.max() - 1e-9 or lo <= cand.min() + 1e-9)
inest = bool(wr > 0.6 or touch)

branch = ("a_calibration_robust" if (not all_pass or not ok_full) else "b_calibration_sensitive")
res = {"branch": branch, "g2_pass": g2p["pass"], "g3_pass": g3p["pass"],
       "dbic_full": db_full, "break_full": brk_full, "joint_pass": ok_full,
       "bootstrap_pass_frac": pass_frac, "brk_ci_lo": float(lo), "brk_ci_hi": float(hi),
       "cand_span": cand_span, "ci_width_over_span": wr, "touch_edge": touch,
       "inestimable": inest, "censored": touch,
       "ci_grade": "sensitivity-grade conditional; delivery status = user adjudication"
                   if ok_full else "n/a",
       "g1_context": g1_ctx,
       "pansci_by_age": {str(a): float(pan_by_age.get(a, np.nan)) for a in PANSCI_AGES},
       "enc4_panelrank_tp_means": {str(t): float(v) for t, v in enc_tp_means.items()},
       "sex_fits": sex_fits,
       "join": {"key": "plate|RT", "joined": n_join, "sex_agreement": sex_agree},
       "scoring": "depth-normalized fractional rank (frozen score / ndet), identical 16-gene synaptic panel both sides"}
log("RESULT branch:", branch)
log("RESULT:", json.dumps(res, default=str))
pd.DataFrame([res]).to_csv(f"{OUT}/calib_joint_fit.csv", index=False)
pd.DataFrame({"age": sel_age, "sex": sel_sex, "sample": sel["sk"].values,
              "score": sc_pansci, "panel_k": kdet_p, "detected_genes": sel_det}).to_csv(
    f"{OUT}/pansci_panelrank_cell_scores.csv", index=False)
g.to_csv(f"{OUT}/pansci_panelrank_sample_means.csv", index=False)

with open(f"{OUT}/calib_report.md", "w") as fh:
    fh.write(
        "# U1 same-cohort scale-calibration sensitivity report (prereg sec 2-3 verbatim)\n\n"
        "## Branch: **%s**\n\n"
        "Scoring (v3, user-adjudicated 2026-12-16; prereg sec 2 formula was mathematically\n"
        "degenerate - mean of panel-internal ranks 1..k is identically (k+1)/2, see prereg sec 6\n"
        "deviation 2): DEPTH-NORMALIZED FRACTIONAL RANK - score = mean(midrank of detected panel\n"
        "genes among ALL detected genes of the nucleus) / ndet - 0.5, NaN if detected panel < 5;\n"
        "ties = midranks; log1p-CP10K; identical formula both sides. This is the frozen\n"
        "enc4_maturity statistic normalized by ndet. Identical frozen panels both sides;\n"
        "join plate|RT full key (Sex cross-validation %.4f); PanSci brain WT ages 3/6/21\n"
        "(v24 actual tiers).\n\n"
        "g1 detection depth = CONTEXT ONLY (scheme-invariant data property; v24 FAIL stands; not a\n"
        "branch criterion per prereg sec 3 S2).\n\n"
        "## S1 ENCODE4 within-cohort (fractional rank vs frozen full-transcriptome ranks)\n\n%s\n\n"
        "## S2 gates + joint fit\n\n%s\n\n"
        "Sensitivity-grade CI rules applied verbatim (strict > 0.6 on candidate domain, edge-touch\n"
        "-> censored). Any verdict-changing consequence is a user-adjudication item, not executed\n"
        "here (prereg sec 1).\n\n## Result\n\n%s\n"
        % (branch, sex_agree, json.dumps(s1_rows, default=str),
           json.dumps(gates, default=str), json.dumps(res, default=str)))
log("DONE branch:", branch)
LOG.close()
