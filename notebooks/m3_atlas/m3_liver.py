# M3 全器官图谱第一步：肝全链（与 M2 管线一致性对照）
#
# 预注册：docs/m3_preregistration.md（commit 36fcdcf，冻结）+ 判据沿用 docs/m2_method_registration.md §1/§2
# 协变量表：docs/m3_discriminator_covariates.md（commit 2578ed1，跑批前登记）
# 用户最终口径 2026-12-12：肝先跑通全链（与 M2 对照）→ 其余 16 器官批量
#
# 本 kernel 交付（肝）：
# 1. aging 轴（300+300 锁定基因集，只读复用）方向 sanity + LOO 噪声（与 M2 对照：δ_noise 274 < δ_bio 388）
# 2. 双转折判定（冻结版 plateau_verdict 原样调用；M2 锚点：M ΔBIC=5.2 monotonic）
# 3. 单转折主结构（n_breaks=1）：ΔBIC1≥6 → 成立；bootstrap CI（判据冻结：宽>0.6×跨度 / 贴端点 / 成功率≥0.6）
#    + HPD 交叉核对；M2 锚点：M ΔBIC=8.6、斜率 298.5→118.1、HPD [4.5,13.5]
# 4. 斜率比 s_last/s_first + bootstrap CI（m3_preregistration §3：加速/减速/方向翻转）
# 5. 判别器内部输入：t2（衰老起点）bootstrap 95% CI 中点——仅内部输入，不对外作点估计
# 6. 雌性全程降描述性（n=2/年龄，不进推断）
# M3 不做 func 标志跑批（预注册 §1 冻结；func 语义 bulk-only 终局，任务 1 已判 No-Go）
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

from plato_assets import (norm_log, rank_score, plateau_verdict,       # noqa: E402
                          bayes_cp_posterior, hpd_interval, bootstrap_breaks,
                          fit_segmented, fit_flat_linear, AGING_HIGH, AGING_LOW)

OUT = "/kaggle/working"
os.makedirs(OUT, exist_ok=True)
SEED = 20261211
N_BOOT = 4000
ORGAN = "Liver"
print("plato_assets loaded:", len(AGING_HIGH), "aging_high,", len(AGING_LOW),
      "aging_low genes", flush=True)

# ---------------------------------------------------------------- 1. 下载 GEO（与 M2 同通路）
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
print("metadata tissues:", sorted(meta["tissue"].unique()), flush=True)
liv = meta[meta["tissue"].str.contains(ORGAN, case=False, na=False)].copy()
print(f"{ORGAN} rows:", len(liv), flush=True)
print(liv.groupby([col_age, col_sex]).size().to_string(), flush=True)
liv[col_age] = liv[col_age].astype(float)
liv[col_sex] = liv[col_sex].astype(str).str[0].str.upper()

# ---------------------------------------------------------------- 2. 读计数矩阵（仅本器官列）
with gzip.open("/tmp/geo/counts.csv.gz", "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
gene_col = cols[0]
organ_names = liv[col_sample].astype(str).tolist()
sample2hdr = {}
for s in organ_names:
    cands = [c for c in cols if c == s or c.startswith(s + ".")]
    if cands:
        sample2hdr[s] = cands[0]
print("matched sample columns:", len(sample2hdr), "/", len(organ_names), flush=True)
usecols = [gene_col] + list(sample2hdr.values())
cnt = pd.read_csv("/tmp/geo/counts.csv.gz", usecols=usecols, index_col=gene_col)
cnt = cnt.rename(columns={v: k for k, v in sample2hdr.items()})
print("counts:", cnt.shape, flush=True)

# 基因集覆盖核查（锁定口径）
idx = set(cnt.index.astype(str))
ag_hi, ag_lo = list(AGING_HIGH), list(AGING_LOW)
cov = {"aging_high": sum(g in idx for g in ag_hi), "aging_low": sum(g in idx for g in ag_lo)}
print("geneset coverage:", cov, "/", len(ag_hi), len(ag_lo), flush=True)
pd.DataFrame([{"geneset": k, "n_total": len(v), "n_found": c} for k, v, c in
              [("aging_high", ag_hi, cov["aging_high"]), ("aging_low", ag_lo, cov["aging_low"])]]
             ).to_csv(f"{OUT}/geneset_coverage.csv", index=False)
if cov["aging_high"] < 0.8 * len(ag_hi) or cov["aging_low"] < 0.8 * len(ag_lo):
    print("FATAL: aging geneset coverage <80%", flush=True)
    sys.exit(1)

# ---------------------------------------------------------------- 3. 评分（全基因参与列内秩）
mat_log = norm_log(cnt.values)
gene_names = [str(g) for g in cnt.index]
s_aging = rank_score(mat_log, gene_names, ag_hi, ag_lo)
scores = pd.DataFrame({"sample": list(cnt.columns), "aging_score": s_aging})
scores = scores.merge(liv[[col_sample, col_age, col_sex]].rename(
    columns={col_sample: "sample", col_age: "age_months", col_sex: "sex"}),
    on="sample", how="left")
assert scores[["aging_score", "age_months", "sex"]].notna().all().all()
scores.to_csv(f"{OUT}/{ORGAN.lower()}_bulk_scores_per_sample.csv", index=False)
print("\n== per-age mean aging (male) ==",
      scores[scores.sex == "M"].groupby("age_months")["aging_score"].mean()
      .round(1).to_string(), flush=True)

# ---------------------------------------------------------------- 4. 方向 sanity + LOO 噪声（aging 轴，与 M2 对照）
from scipy.stats import spearmanr  # noqa: E402

dir_rows, loo_rows = [], []
for sex, g in scores.groupby("sex"):
    rho, p = spearmanr(g["age_months"], g["aging_score"])
    dir_rows.append({"organ": ORGAN, "sex": sex, "spearman_rho": round(rho, 3),
                     "p_value": f"{p:.2e}", "expected": "up", "pass": bool(rho > 0)})
    ages = np.sort(g["age_months"].unique())
    jack_std = []
    for a in ages:
        vals = g.loc[g["age_months"] == a, "aging_score"].values
        if len(vals) < 3:
            jack_std.append(np.nan)
            continue
        loo_means = [(np.sum(vals) - v) / (len(vals) - 1) for v in vals]
        jack_std.append(np.std(loo_means, ddof=1))
    span = (g.loc[g["age_months"] == ages[-1], "aging_score"].mean()
            - g.loc[g["age_months"] == ages[0], "aging_score"].mean())
    loo_rows.append({"organ": ORGAN, "sex": sex, "n_ages": len(ages),
                     "min_reps": int(g.groupby("age_months").size().min()),
                     "delta_noise_mean": round(float(np.nanmean(jack_std)), 4),
                     "delta_noise_max": round(float(np.nanmax(jack_std)), 4),
                     "score_span_first_to_last": round(float(span), 4),
                     "delta_bio_10pct": round(float(abs(span) * 0.10), 4),
                     "noise_lt_bio": bool(np.nanmax(jack_std) < abs(span) * 0.10)})
pd.DataFrame(dir_rows).to_csv(f"{OUT}/direction_sanity.csv", index=False)
pd.DataFrame(loo_rows).to_csv(f"{OUT}/loo_noise_vs_delta_bio.csv", index=False)
print("\n== direction sanity ==", pd.DataFrame(dir_rows).to_string(index=False), flush=True)
print("== LOO noise ==", pd.DataFrame(loo_rows).to_string(index=False), flush=True)

# ---------------------------------------------------------------- 5. 结构判定（预注册 §2 判据，冻结）
def ci_reportable(lo, hi, ux, ci_max_frac_span=0.6, edge_margin_levels=1.0):
    """m2_method_registration §2 冻结判据：CI 过宽 / 贴端点 → 该侧无法估计。"""
    span = float(ux[-1] - ux[0])
    edge_margin = edge_margin_levels * float(np.min(np.diff(ux))) if len(ux) > 1 else span
    touch = (lo <= ux[0] + edge_margin / 2 and hi >= ux[0]) or \
            (hi >= ux[-1] - edge_margin / 2 and lo <= ux[-1])
    wide = (hi - lo) > ci_max_frac_span * span
    return (not touch and not wide), {"touch_edge": bool(touch), "too_wide": bool(wide)}


def m3_verdict(x, y, seed):
    """双转折（冻结 plateau_verdict 原样）→ 单转折主结构（n_breaks=1，判据沿用 §2）→ 斜率比 → t2 内部输入。"""
    ux = np.unique(x)
    fit1 = fit_segmented(x, y, n_breaks=1)
    lin = fit_flat_linear(x, y)
    dbic1 = (lin.bic - fit1.bic) if fit1.ok else np.nan
    row = {"n_obs": len(x), "delta_bic_2brk": np.nan, "verdict_dual": "NA",
           "dual_reasons": "", "delta_bic_1brk": round(dbic1, 1) if fit1.ok else np.nan,
           "single_turn": 0, "t_ci_low": np.nan, "t_ci_high": np.nan,
           "t_reportable": 0, "t_ci_flags": "", "hpd": "NA", "boot_success": np.nan,
           "s1": np.nan, "s2": np.nan, "s1_ci": "NA", "slope_ratio": np.nan,
           "ratio_ci": "NA", "ratio_class": "NA", "t2_midpoint_internal": np.nan}

    # 5a. 双转折（M2 §1/§2 冻结实现原样：plateau_verdict 含斜率模式/CI 判据）
    v = plateau_verdict(x, y, n_breaks=2, n_boot=N_BOOT, seed=seed)
    row["delta_bic_2brk"] = round(v.delta_bic_vs_linear, 1)
    row["dual_reasons"] = "; ".join(v.reasons)
    if v.verdict == "plateau_estimated":
        row["verdict_dual"] = "dual_breakpoint"
        t2ci = v.break_ci.get("t2")
        if t2ci:
            row["t_ci_low"], row["t_ci_high"] = t2ci
            row["t_reportable"] = 1
            row["t2_midpoint_internal"] = round((t2ci[0] + t2ci[1]) / 2, 2)
        row["boot_success"] = round(v.boot_success, 3)
        s1, s3 = v.slope_ci.get("seg1"), v.slope_ci.get("seg3")
        f2 = fit_segmented(x, y, n_breaks=2)
        row["s1"], row["s2"] = round(f2.seg_slopes[0], 1), round(f2.seg_slopes[2], 1)
        row["s1_ci"] = f"({s1[0]:.1f},{s1[1]:.1f})"
        row["slope_ratio"] = round(f2.seg_slopes[2] / f2.seg_slopes[0], 3)
        row["ratio_class"] = classify_ratio(row["slope_ratio"])
        # 斜率比 bootstrap CI（双转折重采样斜率 s3/s1）
        _, arrs_s, _, _ = bootstrap_breaks(x, y, n_boot=N_BOOT, n_breaks=2,
                                           min_levels=2, seed=seed)
        rs = arrs_s[2] / arrs_s[0]
        rs = rs[np.isfinite(rs)]
        if len(rs):
            row["ratio_ci"] = f"({np.percentile(rs, 2.5):.3f},{np.percentile(rs, 97.5):.3f})"
        return row

    # 5b. 单转折主结构（n_breaks=1；ΔBIC1≥6 → 成立）
    if not fit1.ok:
        row["verdict_dual"] = "monotonic"
        return row
    row["verdict_dual"] = "monotonic"
    if dbic1 < 6.0:
        row["t_ci_flags"] = f"delta_bic_1brk={dbic1:.1f}<6"
        return row
    row["single_turn"] = 1
    s1, s2 = fit1.seg_slopes[0], fit1.seg_slopes[1]
    row["s1"], row["s2"] = round(s1, 1), round(s2, 1)
    row["slope_ratio"] = round(s2 / s1, 3)
    row["ratio_class"] = classify_ratio(row["slope_ratio"])

    arrs_b, arrs_s, success, _ = bootstrap_breaks(x, y, n_boot=N_BOOT, n_breaks=1,
                                                  min_levels=2, seed=seed)
    row["boot_success"] = round(success, 3)
    s1b = arrs_s[0][np.isfinite(arrs_s[0])]
    if len(s1b):
        row["s1_ci"] = f"({np.percentile(s1b, 2.5):.1f},{np.percentile(s1b, 97.5):.1f})"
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
    row["t2_midpoint_internal"] = round((lo + hi) / 2, 2)
    grid, logpost = bayes_cp_posterior(x, y, n_breaks=1)
    hpd = hpd_interval(grid, logpost, mass=0.95)
    row["hpd"] = f"[{hpd[0][0]:.1f},{hpd[0][1]:.1f}]" if hpd is not None else "NA"
    return row


def classify_ratio(r):
    if np.isnan(r):
        return "NA"
    if r < 0:
        return "direction_flip"
    return "acceleration" if abs(r) > 1 else "deceleration"


rows = []
for sex_tag, g in scores.groupby("sex"):
    gg = g.sort_values("age_months")
    r = {"organ": ORGAN, "sex": sex_tag, "role": "main" if sex_tag == "M" else "descriptive"}
    r.update(m3_verdict(gg["age_months"].values.astype(float),
                        gg["aging_score"].values.astype(float),
                        SEED if sex_tag == "M" else SEED + 1))
    rows.append(r)
    print(f"\n== {sex_tag} verdict ==", pd.DataFrame([r]).T.to_string(), flush=True)

vt = pd.DataFrame(rows)
vt.to_csv(f"{OUT}/liver_structure_verdict.csv", index=False)
print("\n== structure verdict ==", vt.to_string(index=False), flush=True)

# ---------------------------------------------------------------- 6. M2 锚点对照（管线一致性）
m = vt[(vt.sex == "M")].iloc[0]
anchor = pd.DataFrame([
    {"quantity": "delta_bic_2brk(M aging)", "m2": 5.2, "m3": m["delta_bic_2brk"]},
    {"quantity": "delta_bic_1brk(M aging)", "m2": 8.6, "m3": m["delta_bic_1brk"]},
    {"quantity": "seg1_slope(M aging)", "m2": 298.5, "m3": m["s1"]},
    {"quantity": "seg2_slope(M aging)", "m2": 118.1, "m3": m["s2"]},
    {"quantity": "hpd_t(M aging)", "m2": "[4.5,13.5]", "m3": m["hpd"]}])
anchor.to_csv(f"{OUT}/m2_anchor_comparison.csv", index=False)
print("\n== M2 anchor comparison ==", anchor.to_string(index=False), flush=True)
print("DONE", flush=True)
