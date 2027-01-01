# plato v2 — T1 Regeneron 独立复核（post-submission extension；不改 v1）
# 预注册：v2_regeneron/preregistration.md（2026-12-19，跑前冻结）
# 判据：沿用 m2/m3 冻结判据（ΔBIC1≥6、bootstrap n=4000、成功率≥0.6、CI 宽>0.6×span/贴端点→inestimable）
# 输入：plato-plateau-assets（评分/分段回归）；plato-v2-regeneron-fetch 输出（计数矩阵 + design CSV）
import importlib.util
import os
import sys
import json
import numpy as np
import pandas as pd
from itertools import combinations
from scipy.stats import spearmanr

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)

from plato_assets import (norm_log, rank_score, fit_flat_linear, fit_segmented,  # noqa: E402
                          bootstrap_breaks, bayes_cp_posterior, hpd_interval)

OUT = "/kaggle/working"
SEED = 20261211
N_BOOT = 4000
print("plato_assets loaded:", len(plato_assets.AGING_HIGH), "aging_high,",
      len(plato_assets.AGING_LOW), "aging_low", flush=True)


def find_input(fname):
    roots = ["/kaggle/input/notebooks/williamhlq/plato-v2-regeneron-fetch", "/kaggle/input"]
    for root in roots:
        for dp, _, fns in os.walk(root):
            if fname in fns:
                return os.path.join(dp, fname)
    raise FileNotFoundError(fname)


MOUSE_COUNTS = find_input("GSE314817_mouse_raw_counts_wo_muscle.txt.gz")
RAT_COUNTS = find_input("GSE314970_rat_raw_counts_wo_muscle.txt.gz")
DESIGN_MOUSE = find_input("design_mouse.csv")
DESIGN_RAT = find_input("design_rat.csv")
print("inputs:", MOUSE_COUNTS, RAT_COUNTS, DESIGN_MOUSE, DESIGN_RAT, flush=True)


def ci_reportable(lo, hi, ux, ci_max_frac_span=0.6, edge_margin_levels=1.0):
    span = float(ux[-1] - ux[0])
    edge_margin = edge_margin_levels * float(np.min(np.diff(ux))) if len(ux) > 1 else span
    touch = (lo <= ux[0] + edge_margin / 2 and hi >= ux[0]) or \
            (hi >= ux[-1] - edge_margin / 2 and lo <= ux[-1])
    wide = (hi - lo) > ci_max_frac_span * span
    return (not touch and not wide), {"touch_edge": bool(touch), "too_wide": bool(wide)}


def classify_ratio(r):
    if not np.isfinite(r):
        return "NA"
    if r < 0:
        return "direction_flip"
    return "acceleration" if abs(r) > 1 else "deceleration"


def n_valid_grid(ux, n_breaks, min_levels=2):
    mids = (ux[:-1] + ux[1:]) / 2.0
    cnt = 0
    for combo in combinations(range(len(mids)), n_breaks):
        br = mids[list(combo)]
        edges = [-np.inf, *br, np.inf]
        counts = [np.sum((ux >= edges[i]) & (ux < edges[i + 1])) for i in range(len(edges) - 1)]
        if min(counts) >= min_levels:
            cnt += 1
    return cnt


def verdict_cell(x, y, seed, n_boot=N_BOOT):
    ux = np.unique(x)
    lin = fit_flat_linear(x, y)
    fit1 = fit_segmented(x, y, n_breaks=1)
    fit2 = fit_segmented(x, y, n_breaks=2)
    row = {
        "n_obs": int(len(x)), "n_ages": int(len(ux)),
        "n_min_per_age": int(min(np.sum(x == a) for a in ux)),
        "n_max_per_age": int(max(np.sum(x == a) for a in ux)),
        "lin_slope": round(float(lin.coefs[1]), 4),
        "lin_bic": round(float(lin.bic), 2),
        "delta_bic_1brk": round(float(lin.bic - fit1.bic), 1) if fit1.ok else np.nan,
        "single_turn": 0,
        "s1": np.nan, "s2": np.nan, "slope_ratio": np.nan, "ratio_class": "NA",
        "ratio_ci": "NA", "s1_ci": "NA",
        "boot_success": np.nan,
        "t_ci_low": np.nan, "t_ci_high": np.nan, "t_reportable": 0,
        "t_ci_flags": "", "hpd": "NA",
        "delta_bic_2brk": round(float(lin.bic - fit2.bic), 1) if fit2.ok else np.nan,
        "n_valid_grid_1brk": int(n_valid_grid(ux, 1)),
        "n_valid_grid_2brk": int(n_valid_grid(ux, 2)),
        "dual_note": "constrained",
    }
    rho, p = spearmanr(x, y)
    row["spearman_rho"] = round(float(rho), 3)
    row["spearman_p"] = f"{p:.2e}"
    if not fit1.ok:
        row["t_ci_flags"] = f"fit1_failed:{fit1.fail_reason}"
        return row
    dbic1 = float(lin.bic - fit1.bic)
    if dbic1 < 6.0:
        row["t_ci_flags"] = f"delta_bic_1brk={dbic1:.1f}<6 (near-linear)"
        return row
    row["single_turn"] = 1
    s1, s2 = float(fit1.seg_slopes[0]), float(fit1.seg_slopes[1])
    row["s1"], row["s2"] = round(s1, 4), round(s2, 4)
    ratio = (s2 / s1) if abs(s1) > 1e-12 else np.nan
    row["slope_ratio"] = round(float(ratio), 3) if np.isfinite(ratio) else np.nan
    row["ratio_class"] = classify_ratio(ratio)
    arrs_b, arrs_s, success, _ = bootstrap_breaks(x, y, n_boot=n_boot, n_breaks=1,
                                                  min_levels=2, seed=seed)
    row["boot_success"] = round(float(success), 3)
    s1b = arrs_s[0][np.isfinite(arrs_s[0])]
    if len(s1b):
        row["s1_ci"] = f"({np.percentile(s1b, 2.5):.2f},{np.percentile(s1b, 97.5):.2f})"
    rs = arrs_s[1] / arrs_s[0]
    rs = rs[np.isfinite(rs)]
    if len(rs):
        row["ratio_ci"] = f"({np.percentile(rs, 2.5):.3f},{np.percentile(rs, 97.5):.3f})"
    if success < 0.6:
        row["t_ci_flags"] = f"boot_success={success:.2f}<0.6"
        return row
    lo, hi = np.percentile(arrs_b[0], [2.5, 97.5])
    ok, flags = ci_reportable(lo, hi, ux)
    row["t_ci_flags"] = "; ".join(f"{k}={v}" for k, v in flags.items())
    if not ok:
        return row
    row["t_ci_low"], row["t_ci_high"] = round(float(lo), 2), round(float(hi), 2)
    row["t_reportable"] = 1
    grid, logpost = bayes_cp_posterior(x, y, n_breaks=1)
    hpd = hpd_interval(grid, logpost, mass=0.95)
    row["hpd"] = f"[{hpd[0][0]:.1f},{hpd[0][1]:.1f}]" if hpd is not None else "NA"
    return row


def score_species(counts_path, design_path, species):
    print(f"\n===== scoring {species} =====", flush=True)
    cnt = pd.read_csv(counts_path, sep="\t", index_col=0)
    print("counts:", cnt.shape, flush=True)
    genes = [str(g) for g in cnt.index]
    cf2actual = {}
    for g in genes:
        cf2actual.setdefault(g.casefold(), g)
    hi, lo = [], []
    for g in plato_assets.AGING_HIGH:
        a = cf2actual.get(g.casefold())
        if a is not None:
            hi.append(a)
    for g in plato_assets.AGING_LOW:
        a = cf2actual.get(g.casefold())
        if a is not None:
            lo.append(a)
    print(f"{species} coverage: aging_high {len(hi)}/{len(plato_assets.AGING_HIGH)}, "
          f"aging_low {len(lo)}/{len(plato_assets.AGING_LOW)}", flush=True)
    mat_log = norm_log(cnt.values)
    S = rank_score(mat_log, genes, hi, lo)
    del cnt, mat_log
    design = pd.read_csv(design_path)
    design["sample_id"] = design["sample_id"].astype(str)
    design["age_months"] = design["age"].astype(str).str.extract(r"(\d+)")[0].astype(float)
    design["sex"] = design["sex"].astype(str).str.lower().map({"male": "M", "female": "F"})
    score_map = dict(zip(design["sample_id"].tolist(), S))
    design["aging_score"] = design["sample_id"].map(score_map)
    n_nan = int(design["aging_score"].isna().sum())
    print(f"{species} design rows={len(design)}, scored={int(design['aging_score'].notna().sum())}, nan={n_nan}", flush=True)
    print(f"{species} tissues={design['tissue'].nunique()}, ages={sorted(design['age_months'].dropna().unique().tolist())}, sexes={sorted(design['sex'].dropna().unique().tolist())}", flush=True)
    cov = {"aging_high": len(hi), "aging_low": len(lo), "n_genes_matrix": len(genes)}
    return design, cov


mouse, cov_m = score_species(MOUSE_COUNTS, DESIGN_MOUSE, "mouse")
rat, cov_r = score_species(RAT_COUNTS, DESIGN_RAT, "rat")

rows, age_rows = [], []
cell_idx = 0
for species, df, cov in [("mouse", mouse, cov_m), ("rat", rat, cov_r)]:
    for tissue in sorted(df["tissue"].dropna().unique()):
        for sex in sorted(df["sex"].dropna().unique()):
            g = df[(df["tissue"] == tissue) & (df["sex"] == sex)].dropna(subset=["aging_score", "age_months"])
            if len(g) == 0:
                continue
            x = g["age_months"].values.astype(float)
            y = g["aging_score"].values.astype(float)
            role = "primary" if (species == "mouse" and sex == "M") else "secondary"
            r = {"species": species, "tissue": tissue, "sex": sex, "role": role}
            r.update(verdict_cell(x, y, SEED + cell_idx))
            rows.append(r)
            for a in np.unique(x):
                vals = y[x == a]
                age_rows.append({"species": species, "tissue": tissue, "sex": sex,
                                 "age_months": float(a), "n": int(len(vals)),
                                 "mean": round(float(np.mean(vals)), 3),
                                 "sem": round(float(np.std(vals, ddof=1) / np.sqrt(len(vals))), 3) if len(vals) > 1 else np.nan})
            cell_idx += 1
            print(f"[{species} {tissue} {sex}] n={len(g)} d1={r['delta_bic_1brk']} single={r['single_turn']} "
                  f"ratio={r['slope_ratio']}({r['ratio_class']}) rep={r['t_reportable']} "
                  f"ci=[{r['t_ci_low']},{r['t_ci_high']}] rho={r['spearman_rho']} flags={r['t_ci_flags']}", flush=True)

vt = pd.DataFrame(rows)
vt.to_csv(f"{OUT}/v2_regeneron_verdicts.csv", index=False)
pd.DataFrame(age_rows).to_csv(f"{OUT}/v2_regeneron_age_summary.csv", index=False)

# ---------------- E1–E5 summary ----------------
def sub(species, sex):
    return vt[(vt["species"] == species) & (vt["sex"] == sex)]

summ = {"n_cells": int(len(vt)), "coverage": {"mouse": cov_m, "rat": cov_r}, "endpoints": {}}

e1 = {}
for species, sex in [("mouse", "M"), ("mouse", "F"), ("rat", "M")]:
    s = sub(species, sex)
    hits = s[s["single_turn"] == 1]["tissue"].tolist()
    e1[f"{species}_{sex}"] = {"n_tissues": int(len(s)), "n_single_turn": int(len(hits)),
                              "single_turn_tissues": hits,
                              "n_reportable": int((s["t_reportable"] == 1).sum())}
summ["endpoints"]["E1_near_linear"] = e1

e2 = {}
for species, sex in [("mouse", "M"), ("mouse", "F"), ("rat", "M")]:
    r = vt[(vt["species"] == species) & (vt["sex"] == sex) & (vt["tissue"] == "liver")]
    e2[f"{species}_{sex}"] = r.to_dict("records")
summ["endpoints"]["E2_liver"] = e2

# E3 sex consistency (mouse)
mm = vt[(vt["species"] == "mouse") & (vt["sex"] == "M")].set_index("tissue")
mf = vt[(vt["species"] == "mouse") & (vt["sex"] == "F")].set_index("tissue")
common = sorted(set(mm.index) & set(mf.index))
st_agree = float(np.mean([int(mm.loc[t, "single_turn"]) == int(mf.loc[t, "single_turn"]) for t in common]))
sign_agree = float(np.mean([np.sign(mm.loc[t, "lin_slope"]) == np.sign(mf.loc[t, "lin_slope"]) for t in common]))
rho_dbic = float(spearmanr(mm.loc[common, "delta_bic_1brk"].astype(float), mf.loc[common, "delta_bic_1brk"].astype(float))[0])
sl_ratio = mm.loc[common, "slope_ratio"].astype(float)
sf_ratio = mf.loc[common, "slope_ratio"].astype(float)
mask = np.isfinite(sl_ratio) & np.isfinite(sf_ratio)
rho_ratio = float(spearmanr(sl_ratio[mask], sf_ratio[mask])[0]) if mask.sum() >= 3 else np.nan
summ["endpoints"]["E3_sex_consistency"] = {
    "n_common_tissues": len(common), "single_turn_agreement": st_agree,
    "linear_slope_sign_agreement": sign_agree,
    "delta_bic_cross_tissue_spearman": round(rho_dbic, 3),
    "slope_ratio_cross_tissue_spearman": round(rho_ratio, 3) if np.isfinite(rho_ratio) else None,
    "n_slope_ratio_both": int(mask.sum()),
}

# E4 species consistency (mouse M vs rat M, common tissue names)
rm = vt[(vt["species"] == "rat") & (vt["sex"] == "M")].set_index("tissue")
common_s = sorted(set(mm.index) & set(rm.index))
st_agree_s = float(np.mean([int(mm.loc[t, "single_turn"]) == int(rm.loc[t, "single_turn"]) for t in common_s]))
sign_agree_s = float(np.mean([np.sign(mm.loc[t, "lin_slope"]) == np.sign(rm.loc[t, "lin_slope"]) for t in common_s]))
rho_dbic_s = float(spearmanr(mm.loc[common_s, "delta_bic_1brk"].astype(float), rm.loc[common_s, "delta_bic_1brk"].astype(float))[0])
summ["endpoints"]["E4_species_consistency"] = {
    "n_common_tissues": len(common_s), "common_tissues": common_s,
    "single_turn_agreement": st_agree_s,
    "linear_slope_sign_agreement": sign_agree_s,
    "delta_bic_cross_tissue_spearman": round(rho_dbic_s, 3),
}

summ["endpoints"]["E5_dual"] = {
    "note": "2-brk constrained by design; delta_bic_2brk recorded only",
    "n_valid_grid_2brk_mouse": int(vt[vt.species == "mouse"]["n_valid_grid_2brk"].iloc[0]),
    "n_valid_grid_2brk_rat": int(vt[vt.species == "rat"]["n_valid_grid_2brk"].iloc[0]),
}

with open(f"{OUT}/v2_regeneron_summary.json", "w", encoding="utf-8") as f:
    json.dump(summ, f, ensure_ascii=False, indent=1, default=str)
print("\n=== SUMMARY ===", flush=True)
print(json.dumps(summ, ensure_ascii=False, indent=1, default=str), flush=True)
print("DONE", flush=True)
