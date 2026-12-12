# M2 肝方法学试点（Go/No-Go）：GSE132040 肝 bulk 双转折点估计
#
# 设计（M1 报告 §8.2 定稿 + 计划 §三/§五）：
# - 推断主力 = 雄性 10 年龄点（1..27 月）× n=4；雌性 8 点 × n=2 作稳健性检查
# - 功能标志 = axis2 肝 functional_markers（43 基因，只读复用）；衰老轴作方向 sanity
# - 评分 = singscore 型列内秩评分（dualaxis.scoring 逐位移植口径）
# - 转折点估计 = plateau 模块（本仓库实现）：hinge 分段 OLS + bootstrap CI（主）
#   + 断点网格后验 HPD（敏感性，bcp/mcp 纯 numpy 替代）
# - 报告纪律：转折点只报 CI，不报点估计；"无法估计"不插值
# - Go/No-Go 判据：LOO 噪声 δ_noise < δ_bio（10% 跨度约定，framework_spec QC-1 类比）
#   且方向 sanity 成立
#
# 资产：utility kernel williamhlq/plato-plateau-assets（kernel_sources 挂载）
# —— 单文件 plato_assets.py = plateau 模块平铺拼接 + axis2 锁定肝基因集内嵌。
# 生成链见 plato 仓库 notebooks/m2_assets_kernel/gen_assets.py（偏正经办 #9：
# 本机 GCS 上传通道不通，dataset 上传不可用，kernels push 通道已验证可用）
# 挂载实测（probe kernel v1）：/kaggle/input/notebooks/<user>/<slug>/__script__.py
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

from plato_assets import (norm_log, rank_score, plateau_verdict,      # noqa: E402
                          bayes_cp_posterior, hpd_interval,
                          FUNCTIONAL_MARKERS, AGING_HIGH, AGING_LOW)

OUT = "/kaggle/working"
os.makedirs(OUT, exist_ok=True)
SEED = 20261211
print("plato_assets loaded:", len(FUNCTIONAL_MARKERS), "functional,",
      len(AGING_HIGH), "aging_high,", len(AGING_LOW), "aging_low genes", flush=True)

# ---------------------------------------------------------------- 1. 下载 GEO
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
print("metadata shape:", meta.shape, "| columns:", list(meta.columns), flush=True)
print(meta.head(3).to_string(), flush=True)

# ---------------------------------------------------------------- 2. 肝样本
# metadata 实际列名（v3 运行日志核实）：
#   'Sample name' = 计数列名（A1_384Bulk_Plate1_S1）；'source name' = 组织_动物号（Brain_47）；
#   'characteristics: age' = 月龄数字；'characteristics: sex' = m/f；'raw file' = SRR
col_sample = "Sample name"
col_src = "source name"
col_age = "characteristics: age"
col_sex = "characteristics: sex"
meta["tissue"] = meta[col_src].astype(str).str.rsplit("_", n=1).str[0]
liv = meta[meta["tissue"].str.contains("Liver", case=False, na=False)].copy()
print("liver rows:", len(liv), flush=True)
print(liv.groupby([col_age, col_sex]).size().to_string(), flush=True)
liv[col_age] = liv[col_age].astype(float)
liv[col_sex] = liv[col_sex].astype(str).str[0].str.upper()  # M/F 规范化

# ---------------------------------------------------------------- 3. 读计数矩阵（仅肝列）
with gzip.open("/tmp/geo/counts.csv.gz", "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
print("counts header n_cols:", len(cols), "| first 5:", cols[:5], flush=True)
gene_col = cols[0]
# 计数列头 = '<Sample name>.gencode.vM19'（v4 日志核实），按前缀对齐并回改列名
liv_names = liv[col_sample].astype(str).tolist()
sample2hdr = {}
for s in liv_names:
    cands = [c for c in cols if c == s or c.startswith(s + ".")]
    if cands:
        sample2hdr[s] = cands[0]
print("matched liver sample columns:", len(sample2hdr), "/", len(liv_names), flush=True)
if len(sample2hdr) < len(liv_names):
    miss = [s for s in liv_names if s not in sample2hdr]
    print("WARNING unmatched samples:", miss[:10], flush=True)
usecols = [gene_col] + list(sample2hdr.values())
cnt = pd.read_csv("/tmp/geo/counts.csv.gz", usecols=usecols, index_col=gene_col)
cnt = cnt.rename(columns={v: k for k, v in sample2hdr.items()})
print("counts (liver only):", cnt.shape, flush=True)

# 基因标识符核查（基因集来自 plato_assets 内嵌，axis2 stage 2 锁定口径）
func_genes = list(FUNCTIONAL_MARKERS)
ag_hi = list(AGING_HIGH)
ag_lo = list(AGING_LOW)
idx = set(cnt.index.astype(str))
cov = {"functional_markers": sum(g in idx for g in func_genes),
       "aging_high": sum(g in idx for g in ag_hi),
       "aging_low": sum(g in idx for g in ag_lo)}
print("geneset coverage:", cov, "/", len(func_genes), len(ag_hi), len(ag_lo), flush=True)
pd.DataFrame([cov]).to_csv(f"{OUT}/geneset_coverage.csv", index=False)
cov_tbl = pd.DataFrame({
    "geneset": ["functional_markers", "aging_high", "aging_low"],
    "n_total": [len(func_genes), len(ag_hi), len(ag_lo)],
    "n_found": [cov["functional_markers"], cov["aging_high"], cov["aging_low"]]})
cov_tbl.to_csv(f"{OUT}/geneset_coverage.csv", index=False)
if cov["functional_markers"] < 0.8 * len(func_genes):
    print("FATAL: functional marker coverage <80% —— 基因标识符不匹配，"
          "先检查计数矩阵 index 风格再迭代", flush=True)
    print("index sample:", list(cnt.index[:10]), flush=True)
    sys.exit(1)

# ---------------------------------------------------------------- 4. 评分
# 注意：秩评分需要全基因参与列内排序，不做基因子集（肝列 ~44 列，内存可行）
mat_log = norm_log(cnt.values)  # genes × samples（全基因，仅肝样本列）
gene_names = [str(g) for g in cnt.index]

s_func = rank_score(mat_log, gene_names, func_genes, None)
s_aging = rank_score(mat_log, gene_names, ag_hi, ag_lo)
scores = pd.DataFrame({
    "sample": list(cnt.columns),
    "func_score": s_func,
    "aging_score": s_aging})
scores = scores.merge(liv[[col_sample, col_age, col_sex]].rename(
    columns={col_sample: "sample", col_age: "age_months", col_sex: "sex"}),
    on="sample", how="left")
assert scores[["func_score", "age_months", "sex"]].notna().all().all()
scores.to_csv(f"{OUT}/liver_bulk_scores_per_sample.csv", index=False)
print("\n== per-age mean scores (male) ==",
      scores[scores.sex == "M"].groupby("age_months")[
          ["func_score", "aging_score"]].mean().round(3).to_string(), flush=True)

# ---------------------------------------------------------------- 5. 方向 sanity
from scipy.stats import spearmanr  # noqa: E402

dir_rows = []
for sex, g in scores.groupby("sex"):
    for score_col, expect in [("func_score", "down"), ("aging_score", "up")]:
        rho, p = spearmanr(g["age_months"], g[score_col])
        dir_rows.append({"sex": sex, "score": score_col, "spearman_rho": round(rho, 3),
                         "p_value": f"{p:.2e}", "expected": expect,
                         "pass": bool((rho < 0) if expect == "down" else (rho > 0))})
dir_tbl = pd.DataFrame(dir_rows)
dir_tbl.to_csv(f"{OUT}/direction_sanity.csv", index=False)
print("\n== direction sanity ==", dir_tbl.to_string(index=False), flush=True)
dir_ok = bool(dir_tbl["pass"].all())

# ---------------------------------------------------------------- 6. LOO 噪声 vs δ_bio
loo_rows = []
for sex, g in scores.groupby("sex"):
    for score_col, tag in [("func_score", "func"), ("aging_score", "aging")]:
        ages = np.sort(g["age_months"].unique())
        jack_std = []
        for a in ages:
            vals = g.loc[g["age_months"] == a, score_col].values
            if len(vals) < 3:
                jack_std.append(np.nan)
                continue
            loo_means = [(np.sum(vals) - v) / (len(vals) - 1) for v in vals]
            jack_std.append(np.std(loo_means, ddof=1))
        span = (g.loc[g["age_months"] == ages[-1], score_col].mean()
                - g.loc[g["age_months"] == ages[0], score_col].mean())
        loo_rows.append({
            "sex": sex, "score": tag,
            "n_ages": len(ages), "min_reps": int(g.groupby("age_months").size().min()),
            "delta_noise_mean": round(float(np.nanmean(jack_std)), 4),
            "delta_noise_max": round(float(np.nanmax(jack_std)), 4),
            "score_span_first_to_last": round(float(span), 4),
            "delta_bio_10pct": round(float(abs(span) * 0.10), 4),
            "noise_lt_bio": bool(np.nanmax(jack_std) < abs(span) * 0.10)})
loo_tbl = pd.DataFrame(loo_rows)
loo_tbl.to_csv(f"{OUT}/loo_noise_vs_delta_bio.csv", index=False)
print("\n== LOO noise vs delta_bio ==", loo_tbl.to_string(index=False), flush=True)

# Go 门槛：func 标志在雄性主推断上 δ_noise < δ_bio
go_row = loo_tbl[(loo_tbl.sex == "M") & (loo_tbl.score == "func")]
noise_ok = bool(len(go_row) and go_row.iloc[0]["noise_lt_bio"])
print(f"\nGO GATE: direction_ok={dir_ok} noise_ok={noise_ok}", flush=True)

# ---------------------------------------------------------------- 7. 双转折点估计（只输出 CI）
N_BOOT = 4000
rows = []
for sex, g in scores.groupby("sex"):
    gg = g.sort_values("age_months")
    x = gg["age_months"].values.astype(float)
    y = gg["func_score"].values.astype(float)
    y_ag = gg["aging_score"].values.astype(float)
    v = plateau_verdict(x, y, n_breaks=2, n_boot=N_BOOT, seed=SEED)
    v_ag = plateau_verdict(x, y_ag, n_breaks=2, n_boot=N_BOOT, seed=SEED + 1)
    grid, logpost = bayes_cp_posterior(x, y, n_breaks=2)
    hpd = hpd_interval(grid, logpost, mass=0.95)
    grid_a, logpost_a = bayes_cp_posterior(x, y_ag, n_breaks=2)
    hpd_a = hpd_interval(grid_a, logpost_a, mass=0.95)
    t1, t2 = v.break_ci.get("t1"), v.break_ci.get("t2")
    rows.append({
        "sex": sex, "score": "func", "verdict": v.verdict,
        "t1_ci_low": t1[0] if t1 else np.nan, "t1_ci_high": t1[1] if t1 else np.nan,
        "t2_ci_low": t2[0] if t2 else np.nan, "t2_ci_high": t2[1] if t2 else np.nan,
        "bayes_t1_hpd": f"[{hpd[0][0]:.1f},{hpd[0][1]:.1f}]" if hpd is not None else "NA",
        "bayes_t2_hpd": f"[{hpd[1][0]:.1f},{hpd[1][1]:.1f}]" if hpd is not None else "NA",
        "boot_success": round(v.boot_success, 3),
        "delta_bic_vs_linear": round(v.delta_bic_vs_linear, 1),
        "seg1_slope_ci": f"({v.slope_ci.get('seg1', (np.nan, np.nan))[0]:.3g},"
                         f"{v.slope_ci.get('seg1', (np.nan, np.nan))[1]:.3g})",
        "seg2_slope_ci": f"({v.slope_ci.get('seg2', (np.nan, np.nan))[0]:.3g},"
                         f"{v.slope_ci.get('seg2', (np.nan, np.nan))[1]:.3g})",
        "seg3_slope_ci": f"({v.slope_ci.get('seg3', (np.nan, np.nan))[0]:.3g},"
                         f"{v.slope_ci.get('seg3', (np.nan, np.nan))[1]:.3g})",
        "reasons": "; ".join(v.reasons),
        "n_boot": N_BOOT})
    t1a, t2a = v_ag.break_ci.get("t1"), v_ag.break_ci.get("t2")
    rows.append({
        "sex": sex, "score": "aging", "verdict": v_ag.verdict,
        "t1_ci_low": t1a[0] if t1a else np.nan, "t1_ci_high": t1a[1] if t1a else np.nan,
        "t2_ci_low": t2a[0] if t2a else np.nan, "t2_ci_high": t2a[1] if t2a else np.nan,
        "bayes_t1_hpd": f"[{hpd_a[0][0]:.1f},{hpd_a[0][1]:.1f}]" if hpd_a is not None else "NA",
        "bayes_t2_hpd": f"[{hpd_a[1][0]:.1f},{hpd_a[1][1]:.1f}]" if hpd_a is not None else "NA",
        "boot_success": round(v_ag.boot_success, 3),
        "delta_bic_vs_linear": round(v_ag.delta_bic_vs_linear, 1),
        "seg1_slope_ci": f"({v_ag.slope_ci.get('seg1', (np.nan, np.nan))[0]:.3g},"
                         f"{v_ag.slope_ci.get('seg1', (np.nan, np.nan))[1]:.3g})",
        "seg2_slope_ci": f"({v_ag.slope_ci.get('seg2', (np.nan, np.nan))[0]:.3g},"
                         f"{v_ag.slope_ci.get('seg2', (np.nan, np.nan))[1]:.3g})",
        "seg3_slope_ci": f"({v_ag.slope_ci.get('seg3', (np.nan, np.nan))[0]:.3g},"
                         f"{v_ag.slope_ci.get('seg3', (np.nan, np.nan))[1]:.3g})",
        "reasons": "; ".join(v_ag.reasons),
        "n_boot": N_BOOT})
verdict_tbl = pd.DataFrame(rows)
verdict_tbl.to_csv(f"{OUT}/liver_breakpoint_verdicts.csv", index=False)
print("\n== breakpoint verdicts (CI only; months; 人等效 1m=13y..27m=75y) ==",
      verdict_tbl.to_string(index=False), flush=True)

# ---------------------------------------------------------------- 8. 结论行
print("\n== M2 SUMMARY ==", flush=True)
print(f"direction sanity: {'PASS' if dir_ok else 'FAIL'}", flush=True)
print(f"GO gate (delta_noise < delta_bio, male func): "
      f"{'PASS' if noise_ok else 'FAIL'}", flush=True)
for _, r in verdict_tbl.iterrows():
    print(f"{r['sex']}/{r['score']}: {r['verdict']} "
          f"t1_ci=[{r['t1_ci_low']},{r['t1_ci_high']}] "
          f"t2_ci=[{r['t2_ci_low']},{r['t2_ci_high']}] "
          f"boot={r['boot_success']} dBIC={r['delta_bic_vs_linear']}", flush=True)
print("DONE", flush=True)
