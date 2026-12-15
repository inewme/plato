# M1c per-gene segmented-regression alternative analysis (prereg docs/m1c_pergene_prereg.md, commit 13b796c, frozen before push)
# v2 (U8 remediation, second-round review; criteria unchanged): per-gene flags archived for ALL
# organs x sexes (v1 archived liver only - preregistration-statistic archiving defect registered in
# the v1 execution record). Same data / normalization / fitter / criteria as v1 verbatim; only the
# output layer is extended.
# GSE132040 bulk counts; per-organ per-sex per-gene linear vs 1-brk vs 2-brk
# Fast grid fitter: breakpoint grid = interior age levels x[1:-1] (same convention as M3/ENCODE4 kernels);
# BIC formula identical to M2 method registration: n*ln(SSR/n) + k*ln(n), k = 2 / 3 / 5.
# Sign convention: bulk (delta = BIC(linear) - BIC(structured)), pass >= +6.
# This module does NOT recompute M3 verdicts (frozen artifacts authoritative); it adds the per-gene layer.
import importlib.util
import gzip
import os
import subprocess
import sys

import numpy as np
import pandas as pd

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)

from plato_assets import norm_log, rank_score, fit_flat_linear, AGING_HIGH, AGING_LOW  # noqa: E402

OUT = "/kaggle/working"
PASS = 6.0
DET_FRAC = 0.20

# ---------------------------------------------------------------- 1. data (same path as M2/M3 kernels)
SUPP = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
        "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz")
META = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
        "GSE132040_MACA_Bulk_metadata.csv.gz")
os.makedirs("/tmp/geo", exist_ok=True)
for url, dst in [(SUPP, "/tmp/geo/counts.csv.gz"), (META, "/tmp/geo/meta.csv.gz")]:
    if not os.path.exists(dst):
        subprocess.run(["wget", "-q", "-O", dst, url], check=True)
    print(dst, os.path.getsize(dst), "bytes", flush=True)

meta = pd.read_csv("/tmp/geo/meta.csv.gz")
col_sample, col_src = "Sample name", "source name"
col_age, col_sex = "characteristics: age", "characteristics: sex"
meta["tissue"] = meta[col_src].astype(str).str.rsplit("_", n=1).str[0]
meta = meta[pd.to_numeric(meta[col_age], errors="coerce").notna()].copy()
meta[col_age] = pd.to_numeric(meta[col_age]).astype(float)
meta[col_sex] = meta[col_sex].astype(str).str[0].str.upper()

TISSUE_PATTERNS = {
    "BAT": ["brown_adipose", "brown adipose", "bat"],
    "GAT": ["gonadal_adipose", "gonadal adipose", "gat"],
    "MAT": ["mesenteric_adipose", "mesenteric adipose", "mat"],
    "SCAT": ["subcutaneous_adipose", "subcutaneous adipose", "scat"],
    "small_intestine": ["small_intestine", "small intestine"],
    "bone": ["bone"], "brain": ["brain"], "heart": ["heart"], "kidney": ["kidney"],
    "muscle": ["muscle"], "liver": ["liver"], "lung": ["lung"], "marrow": ["marrow"],
    "pancreas": ["pancreas"], "skin": ["skin"], "spleen": ["spleen"], "WBC": ["wbc"]}
tissues_all = sorted(meta["tissue"].unique())
ORGAN_OF_TISSUE = {}
for organ, pats in TISSUE_PATTERNS.items():
    hits = [t for t in tissues_all if any(p in t.lower() for p in pats)]
    if hits:
        ORGAN_OF_TISSUE[hits[0]] = organ
print("mapped:", ORGAN_OF_TISSUE, flush=True)

with gzip.open("/tmp/geo/counts.csv.gz", "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
gene_col = cols[0]
meta["hdr"] = meta[col_sample].astype(str).map(
    lambda s: next((c for c in cols if c == s or c.startswith(s + ".")), None))
meta = meta[meta["hdr"].notna()].copy()
cnt = pd.read_csv("/tmp/geo/counts.csv.gz", index_col=gene_col)
hdr2sample = dict(zip(meta["hdr"].astype(str), meta[col_sample].astype(str)))
cnt = cnt.rename(columns=hdr2sample)
want = meta[col_sample].astype(str).tolist()
cnt = cnt[want]
print("counts matrix:", cnt.shape, flush=True)

mat_log = norm_log(cnt.values)
gene_names = np.array([str(g) for g in cnt.index])
del cnt
idx = set(gene_names)
ag_hi = [g for g in AGING_HIGH if g in idx]
ag_lo = [g for g in AGING_LOW if g in idx]
func44 = [g for g in getattr(plato_assets, "FUNCTIONAL_MARKERS", []) if g in idx]
print(f"panel coverage: aging_high {len(ag_hi)}/{len(AGING_HIGH)}, aging_low {len(ag_lo)}/{len(AGING_LOW)}, func44 {len(func44)}/44", flush=True)
gene_pos = {g: i for i, g in enumerate(gene_names)}
# cnt columns were reordered to `want` (= meta row order), so mat_log columns map 1:1 to meta rows
sample_pos = {s: i for i, s in enumerate(meta[col_sample].astype(str))}
print("sample columns mapped:", len(sample_pos), flush=True)


def ols_ssr(X, Y):
    """X: n x k design; Y: n x G gene matrix (genes in columns). Returns SSR (G,), beta (k, G)."""
    XtX = X.T @ X
    XtX_inv = np.linalg.inv(XtX)
    beta = XtX_inv @ (X.T @ Y)          # k x G
    fitted = X @ beta                    # n x G
    resid = Y - fitted                   # n x G
    ssr = np.einsum("ij,ij->j", resid, resid)
    return np.maximum(ssr, 1e-12), beta


def bic_vec(ssr, n, k):
    return n * np.log(ssr / n) + k * np.log(n)


def seg_slopes_1brk(x, c, beta):
    """beta rows: [intercept, seg1 slope, seg2 slope] for X=[1, min(x,c), max(0,x-c)]."""
    return beta[1, :], beta[1, :] + beta[2, :]


def analyze_organ(Y, x):
    """Y: G x n (genes x samples, sorted by x) or n x G; internally normalized to n x G.
    Returns per-gene arrays: dbic1, dbic2, brk1 (nan=not chosen), slopes."""
    if Y.shape[0] != len(x):
        Y = Y.T
    n, G = len(x), Y.shape[1]
    Xlin = np.vstack([np.ones_like(x), x]).T
    ssr_lin, _ = ols_ssr(Xlin, Y)
    bic_lin = bic_vec(ssr_lin, n, 2)

    ux = np.unique(x)
    grid = ux[1:-1]
    # 1-brk
    best_bic1 = np.full(G, np.inf); best_c1 = np.full(G, np.nan); best_b1 = None
    for c in grid:
        Xb = np.vstack([np.ones_like(x), np.minimum(x, c), np.maximum(0.0, x - c)]).T
        ssr_b, beta_b = ols_ssr(Xb, Y)
        b = bic_vec(ssr_b, n, 3)
        m = b < best_bic1
        best_bic1[m] = b[m]; best_c1[m] = c
        if best_b1 is None:
            best_b1 = np.full((3, G), np.nan)
        best_b1[:, m] = beta_b[:, m]
    dbic1 = bic_lin - best_bic1
    # 2-brk
    best_bic2 = np.full(G, np.inf); best_c2 = np.full(G, np.nan)
    for i, c1 in enumerate(grid):
        for c2 in grid[i + 1:]:
            Xb = np.vstack([np.ones_like(x), np.minimum(x, c1),
                            np.maximum(0.0, np.minimum(x, c2) - c1),
                            np.maximum(0.0, x - c2)]).T
            ssr_b, _ = ols_ssr(Xb, Y)
            b = bic_vec(ssr_b, n, 5)
            m = b < best_bic2
            best_bic2[m] = b[m]; best_c2[m] = c2
    dbic2 = bic_lin - best_bic2
    s1 = best_b1[1, :] if best_b1 is not None else np.full(G, np.nan)
    s2 = (best_b1[1, :] + best_b1[2, :]) if best_b1 is not None else np.full(G, np.nan)
    return dbic1, dbic2, best_c1, s1, s2, ux


summary_rows, brk_rows, liver_rows, pergene_rows = [], [], [], []
sanity_rows = []

for tissue_str, organ in sorted(ORGAN_OF_TISSUE.items()):
    g = meta[meta.tissue == tissue_str]
    if len(g) == 0:
        print(f"WARNING no samples for tissue '{tissue_str}' -> {organ}", flush=True)
        continue
    for sex_tag, gg in g.groupby(col_sex):
        gg = gg.sort_values(col_age)
        x = gg[col_age].values.astype(float)
        Y = mat_log[:, [sample_pos[s] for s in gg[col_sample].astype(str)]]
        det = (Y > 0).mean(axis=1)
        keep = det >= DET_FRAC
        Yk = Y[keep]
        gn = gene_names[keep]
        dbic1, dbic2, c1, s1, s2, ux = analyze_organ(Yk, x)
        pass1 = dbic1 >= PASS
        pass2 = dbic2 >= PASS
        pos = {g: i for i, g in enumerate(gn)}
        role = "main" if sex_tag == "M" else "descriptive"
        row = {"organ": organ, "sex": sex_tag, "role": role,
               "n_genes_tested": int(keep.sum()),
               "n_pass_1brk": int(pass1.sum()), "frac_pass_1brk": round(float(pass1.mean()), 4),
               "n_pass_2brk_vs_linear": int(pass2.sum()), "frac_pass_2brk": round(float(pass2.mean()), 4),
               "median_brk_pass1": float(np.nanmedian(c1[pass1])) if pass1.any() else np.nan,
               "brk_q25_pass1": float(np.nanpercentile(c1[pass1], 25)) if pass1.any() else np.nan,
               "brk_q75_pass1": float(np.nanpercentile(c1[pass1], 75)) if pass1.any() else np.nan}
        for tag, members in [("aging_high", ag_hi), ("aging_low", ag_lo)] + \
                            ([("func44", func44)] if organ == "liver" else []):
            gi = [pos[g] for g in members if g in pos]
            if gi:
                gi = np.array(gi)
                row[f"n_{tag}"] = len(members); row[f"n_{tag}_found"] = len(gi)
                row[f"n_{tag}_pass1"] = int(pass1[gi].sum())
                row[f"frac_{tag}_pass1"] = round(float(pass1[gi].mean()), 4)
        summary_rows.append(row)
        # breakpoint distribution of passing genes (P3 input)
        if pass1.any():
            for age_val, cntv in zip(*np.unique(c1[pass1], return_counts=True)):
                brk_rows.append({"organ": organ, "sex": sex_tag, "break_months": float(age_val), "n_genes": int(cntv)})
        # U8 v2: per-gene flags for ALL organs (v1 archived liver only)
        for i_, gname in enumerate(gn):
            r_ = {"organ": organ, "sex": sex_tag, "gene": gname,
                  "dbic_1brk": round(float(dbic1[i_]), 2), "dbic_2brk": round(float(dbic2[i_]), 2),
                  "brk_1brk": float(c1[i_]), "s1": float(s1[i_]), "s2": float(s2[i_]),
                  "is_aging_high": gname in ag_hi, "is_aging_low": gname in ag_lo,
                  "is_func44": gname in func44}
            pergene_rows.append(r_)
            if organ == "liver":
                liver_rows.append(r_)
        print(f"{organ} {sex_tag}: tested={keep.sum()} pass1={pass1.sum()} ({pass1.mean():.3f}) "
              f"pass2={pass2.sum()} ({pass2.mean():.3f})", flush=True)

# sanity: fast fitter on the M3 liver-M aging-axis score trajectory (aggregation check, not a verdict recompute)
sc = rank_score(mat_log, list(gene_names), ag_hi, ag_lo)
sc_df = pd.DataFrame({"tissue": meta.tissue.values, "sex": meta[col_sex].values,
                      "age": meta[col_age].values, "s": sc})
sc_df["organ"] = sc_df.tissue.map(ORGAN_OF_TISSUE)
livM = sc_df[(sc_df.organ == "liver") & (sc_df.sex == "M")].sort_values("age")
y_s = livM.s.values.astype(float)
x_s = livM.age.values.astype(float)
db1, db2, c1s, _, _, _ = analyze_organ(y_s[None, :], x_s)
sanity_rows.append({"check": "liver_M_aging_score_fast_fitter", "delta_bic_1brk": round(float(db1[0]), 2),
                    "delta_bic_2brk": round(float(db2[0]), 2), "brk": float(c1s[0]),
                    "m3_frozen_reference": "dBIC_1brk=8.6, t2 CI [4.5,16.5], HPD [4.5,13.5]"})
print("sanity:", sanity_rows, flush=True)

pd.DataFrame(summary_rows).to_csv(f"{OUT}/pergene_segsummary.csv", index=False)
pd.DataFrame(brk_rows).to_csv(f"{OUT}/pergene_break_distribution.csv", index=False)
pd.DataFrame(pergene_rows).to_csv(f"{OUT}/pergene_allorgans_pergene.csv", index=False)
pd.DataFrame(liver_rows).to_csv(f"{OUT}/pergene_liver_pergene.csv", index=False)
pd.DataFrame(sanity_rows).to_csv(f"{OUT}/pergene_sanity.csv", index=False)
print(f"per-gene rows: {len(pergene_rows)} (all organs x sexes), liver subset: {len(liver_rows)}", flush=True)
print("DONE", flush=True)
