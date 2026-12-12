# M3 全器官图谱跑批：GSE132040 bulk 17 器官 × 雄性 aging 轴（主推断）+ 雌性描述性
# + 跨器官判别器（预注册四分支）
#
# 预注册：docs/m3_preregistration.md（commit 36fcdcf，冻结，早于本跑批任何结果查看）
# 判据：docs/m2_method_registration.md §1/§2 整体沿用（冻结）
# 协变量表：docs/m3_discriminator_covariates.md（commit 2578ed1，跑批前登记；kernel 内嵌数值与表逐字一致）
# 用户最终口径 2026-12-12：肝先跑通全链对照 M2 → 其余 16 器官批量；判别器四分支对号入座
# M3 不做 func 标志跑批（预注册 §1；func 语义 bulk-only 终局）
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
SEED = 20261211
N_BOOT = 4000
print("plato_assets loaded:", len(AGING_HIGH), "aging_high,", len(AGING_LOW),
      "aging_low genes", flush=True)

# ---------------------------------------------------------------- 0. 判别器协变量（与 commit 2578ed1 表逐字一致）
COV_A = {  # 成熟时间线（月；只取序）
    "bone": 5.0, "brain": 3.0, "heart": 1.0, "kidney": 0.5, "liver": 1.0,
    "lung": 1.0, "marrow": 1.0, "spleen": 1.0, "WBC": 2.0, "pancreas": 1.0,
    "skin": 1.5, "small_intestine": 1.0, "muscle": 1.5, "BAT": 0.5,
    "GAT": 1.5, "SCAT": 1.0, "MAT": 1.0}
COV_B = {  # 衰老签名强度（1 最强 → 5 最弱；只取序）
    "WBC": 1, "marrow": 1, "spleen": 1, "skin": 2, "bone": 2,
    "muscle": 3, "BAT": 3, "small_intestine": 3, "kidney": 4, "lung": 4,
    "GAT": 4, "SCAT": 4, "MAT": 4, "heart": 5, "brain": 5, "pancreas": 5, "liver": 5}
print("== covariates (commit 2578ed1, frozen) ==", flush=True)
for k in sorted(COV_A):
    print(f"  {k:15s} A={COV_A[k]}  B={COV_B[k]}", flush=True)

# ---------------------------------------------------------------- 1. 下载 GEO（与 M2/M3 肝同通路）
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
print("age column raw values:", meta[col_age].value_counts(dropna=False).to_dict(), flush=True)
bad_age = meta[pd.to_numeric(meta[col_age], errors="coerce").isna()]
if len(bad_age):
    print(f"WARNING dropping {len(bad_age)} non-numeric age rows:",
          bad_age[[col_sample, col_age]].head(10).to_dict("records"), flush=True)
    meta = meta[pd.to_numeric(meta[col_age], errors="coerce").notna()].copy()
meta[col_age] = pd.to_numeric(meta[col_age]).astype(float)
meta[col_sex] = meta[col_sex].astype(str).str[0].str.upper()

# ---------------------------------------------------------------- 2. tissue → organ 映射（以 metadata 实际值为准）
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
print("\n== metadata tissue strings ==", flush=True)
for t in tissues_all:
    print(f"  {t}: n={int((meta['tissue'] == t).sum())}", flush=True)
ORGAN_OF_TISSUE = {}
for organ, pats in TISSUE_PATTERNS.items():
    hits = [t for t in tissues_all if any(p in t.lower() for p in pats)]
    if hits:
        ORGAN_OF_TISSUE[hits[0]] = organ
print("mapped:", ORGAN_OF_TISSUE, flush=True)
missing = [o for o in COV_A if o not in ORGAN_OF_TISSUE.values()]
print("organs not found in metadata:", missing, flush=True)

# ---------------------------------------------------------------- 3. 读全计数矩阵（一次性，947 列）
with gzip.open("/tmp/geo/counts.csv.gz", "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
gene_col = cols[0]
print("counts header n_cols:", len(cols), flush=True)
meta["hdr"] = meta[col_sample].astype(str).map(
    lambda s: next((c for c in cols if c == s or c.startswith(s + ".")), None))
if meta["hdr"].isna().any():
    miss = meta.loc[meta["hdr"].isna(), col_sample].head(10).tolist()
    print("WARNING unmatched sample columns:", miss, flush=True)
meta = meta[meta["hdr"].notna()].copy()
print("samples with count columns:", len(meta), flush=True)
cnt = pd.read_csv("/tmp/geo/counts.csv.gz", index_col=gene_col)
# 列名 '<Sample>.gencode.vM19' → 用 M2 同款前缀匹配结果（meta['hdr']）映射回 Sample name
hdr2sample = dict(zip(meta["hdr"].astype(str), meta[col_sample].astype(str)))
renamed = cnt.rename(columns=hdr2sample)
want = meta[col_sample].astype(str).tolist()
have = [c for c in want if c in renamed.columns]
if len(have) < len(want):
    miss = [c for c in want if c not in renamed.columns][:10]
    print("FATAL: columns missing after rename:", miss, flush=True)
    sys.exit(1)
cnt = renamed[want]
print("counts matrix:", cnt.shape, flush=True)

# ---------------------------------------------------------------- 4. 逐器官评分 + 结构判定
ag_hi, ag_lo = list(AGING_HIGH), list(AGING_LOW)
idx = set(cnt.index.astype(str))
cov_h = sum(g in idx for g in ag_hi)
cov_l = sum(g in idx for g in ag_lo)
print(f"geneset coverage: aging_high {cov_h}/{len(ag_hi)}, aging_low {cov_l}/{len(ag_lo)}",
      flush=True)
pd.DataFrame([{"geneset": "aging_high", "n_total": len(ag_hi), "n_found": cov_h},
              {"geneset": "aging_low", "n_total": len(ag_lo), "n_found": cov_l}]
             ).to_csv(f"{OUT}/geneset_coverage.csv", index=False)

mat_log = norm_log(cnt.values)
gene_names = [str(g) for g in cnt.index]
S_aging = rank_score(mat_log, gene_names, ag_hi, ag_lo)
scores = pd.DataFrame({"sample": meta[col_sample].astype(str).values,
                       "tissue": meta["tissue"].values, "organ": "", "sex": meta[col_sex].values,
                       "age_months": meta[col_age].values, "aging_score": S_aging})
scores["organ"] = scores["tissue"].map(ORGAN_OF_TISSUE)
del mat_log, cnt


def ci_reportable(lo, hi, ux, ci_max_frac_span=0.6, edge_margin_levels=1.0):
    """m2_method_registration §2 冻结判据：CI 过宽 / 贴端点 → 该侧无法估计。"""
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


def m3_verdict(x, y, seed):
    """双转折（冻结 plateau_verdict 原样）→ 单转折主结构（判据沿用 §2）→ 斜率比 → t2 内部输入。"""
    ux = np.unique(x)
    fit1 = fit_segmented(x, y, n_breaks=1)
    lin = fit_flat_linear(x, y)
    dbic1 = (lin.bic - fit1.bic) if fit1.ok else np.nan
    row = {"n_obs": len(x), "n_ages": len(ux),
           "delta_bic_2brk": np.nan, "verdict_dual": "NA", "dual_reasons": "",
           "delta_bic_1brk": round(dbic1, 1) if fit1.ok else np.nan,
           "single_turn": 0, "t_ci_low": np.nan, "t_ci_high": np.nan,
           "t_reportable": 0, "t_ci_flags": "", "hpd": "NA", "boot_success": np.nan,
           "s1": np.nan, "s2": np.nan, "s1_ci": "NA",
           "slope_ratio": np.nan, "ratio_ci": "NA", "ratio_class": "NA",
           "t2_midpoint_internal": np.nan}

    v = plateau_verdict(x, y, n_breaks=2, n_boot=N_BOOT, seed=seed)
    row["delta_bic_2brk"] = round(v.delta_bic_vs_linear, 1)
    row["dual_reasons"] = "; ".join(v.reasons)
    row["boot_success"] = round(v.boot_success, 3)
    if v.verdict == "plateau_estimated":
        row["verdict_dual"] = "dual_breakpoint"
        t2ci = v.break_ci.get("t2")
        if t2ci:
            row["t_ci_low"], row["t_ci_high"] = t2ci
            row["t_reportable"] = 1
            row["t2_midpoint_internal"] = round((t2ci[0] + t2ci[1]) / 2, 2)
        f2 = fit_segmented(x, y, n_breaks=2)
        row["s1"], row["s2"] = round(f2.seg_slopes[0], 1), round(f2.seg_slopes[2], 1)
        row["slope_ratio"] = round(f2.seg_slopes[2] / f2.seg_slopes[0], 3)
        row["ratio_class"] = classify_ratio(row["slope_ratio"])
        s1ci = v.slope_ci.get("seg1")
        if s1ci:
            row["s1_ci"] = f"({s1ci[0]:.1f},{s1ci[1]:.1f})"
        _, arrs_s, _, _ = bootstrap_breaks(x, y, n_boot=N_BOOT, n_breaks=2,
                                           min_levels=2, seed=seed)
        rs = arrs_s[2] / arrs_s[0]
        rs = rs[np.isfinite(rs)]
        if len(rs):
            row["ratio_ci"] = f"({np.percentile(rs, 2.5):.3f},{np.percentile(rs, 97.5):.3f})"
        return row

    row["verdict_dual"] = "monotonic"
    if not fit1.ok:
        row["t_ci_flags"] = f"fit1_failed:{fit1.fail_reason}"
        return row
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


from scipy.stats import spearmanr  # noqa: E402

verdict_rows, dir_rows, loo_rows = [], [], []
organs = [o for o in COV_A if o in ORGAN_OF_TISSUE.values()]
for organ in sorted(organs):
    g_all = scores[scores.organ == organ]
    print(f"\n===== {organ} ({len(g_all)} samples) =====", flush=True)
    for sex_tag, g in g_all.groupby("sex"):
        gg = g.sort_values("age_months")
        x = gg["age_months"].values.astype(float)
        y = gg["aging_score"].values.astype(float)
        rho, p = spearmanr(x, y)
        dir_rows.append({"organ": organ, "sex": sex_tag, "spearman_rho": round(rho, 3),
                         "p_value": f"{p:.2e}", "expected": "up", "pass": bool(rho > 0)})
        ages = np.unique(x)
        jack_std = []
        for a in ages:
            vals = y[x == a]
            if len(vals) < 3:
                jack_std.append(np.nan)
                continue
            loo_means = [(np.sum(vals) - v) / (len(vals) - 1) for v in vals]
            jack_std.append(np.std(loo_means, ddof=1))
        span = y[x == ages[-1]].mean() - y[x == ages[0]].mean()
        loo_rows.append({"organ": organ, "sex": sex_tag, "n_ages": len(ages),
                         "min_reps": int(np.min([np.sum(x == a) for a in ages])),
                         "delta_noise_mean": round(float(np.nanmean(jack_std)), 4),
                         "delta_noise_max": round(float(np.nanmax(jack_std)), 4),
                         "score_span_first_to_last": round(float(span), 4),
                         "delta_bio_10pct": round(float(abs(span) * 0.10), 4),
                         "noise_lt_bio": bool(np.nanmax(jack_std) < abs(span) * 0.10)})
        r = {"organ": organ, "sex": sex_tag,
             "role": "main" if sex_tag == "M" else "descriptive"}
        r.update(m3_verdict(x, y, SEED if sex_tag == "M" else SEED + 1))
        verdict_rows.append(r)
        print(f"  {sex_tag}: dual_dBIC={r['delta_bic_2brk']} 1brk_dBIC={r['delta_bic_1brk']} "
              f"verdict={r['verdict_dual']} single_turn={r['single_turn']} "
              f"t_ci=[{r['t_ci_low']},{r['t_ci_high']}] hpd={r['hpd']} "
              f"ratio={r['slope_ratio']}({r['ratio_class']}) "
              f"t2mid={r['t2_midpoint_internal']} | flags={r['t_ci_flags']}", flush=True)

scores.to_csv(f"{OUT}/atlas_bulk_scores_per_sample.csv", index=False)
vt = pd.DataFrame(verdict_rows)
vt.to_csv(f"{OUT}/atlas_structure_verdicts.csv", index=False)
pd.DataFrame(dir_rows).to_csv(f"{OUT}/atlas_direction_sanity.csv", index=False)
pd.DataFrame(loo_rows).to_csv(f"{OUT}/atlas_loo_noise.csv", index=False)
print("\n== structure verdicts (male main) ==",
      vt[vt.role == "main"].to_string(index=False), flush=True)

# ---------------------------------------------------------------- 5. 判别器（预注册 §5 四分支，冻结）
main = vt[(vt.role == "main") & (vt.t_reportable == 1)].copy()
exited = vt[(vt.role == "main") & (vt.t_reportable == 0)]["organ"].tolist()
usable = sorted(set(main["organ"]) & set(COV_A))
print(f"\n== discriminator: usable organs={len(usable)} {usable}", flush=True)
print(f"   exited (CI inestimable): {exited}", flush=True)

disc_rows = [{"organ": o,
              "t2_midpoint_internal": float(main.loc[main.organ == o, "t2_midpoint_internal"].iloc[0]),
              "cov_A_maturation": COV_A[o], "cov_B_aging_rank": COV_B[o]}
             for o in usable]
disc = pd.DataFrame(disc_rows)
disc.to_csv(f"{OUT}/discriminator_inputs.csv", index=False)
print(disc.to_string(index=False), flush=True)


def spearman_perm(a, b, n_perm=10000, seed=20261211):
    """Spearman ρ + 器官置换检验（B=10000, seed=20261211, 双侧；预注册 §5 冻结）。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    rho_obs = spearmanr(a, b)[0]
    rng = np.random.default_rng(seed)
    n = len(a)
    cnt_ge = 0
    for _ in range(n_perm):
        bp = b[rng.permutation(n)]
        if abs(spearmanr(a, bp)[0]) >= abs(rho_obs) - 1e-12:
            cnt_ge += 1
    return float(rho_obs), (cnt_ge + 1) / (n_perm + 1)


if len(usable) < 6:
    outcome, rho_A, rho_B, p_A, p_B = "discriminator_inestimable_few_organs", np.nan, np.nan, np.nan, np.nan
    print("usable organs <6 → discriminator_inestimable（预注册 §5 冻结）", flush=True)
else:
    rho_A, p_A = spearman_perm(disc["t2_midpoint_internal"], disc["cov_A_maturation"])
    rho_B, p_B = spearman_perm(disc["t2_midpoint_internal"], disc["cov_B_aging_rank"])
    print(f"\nρ_A(t2 vs 成熟时间线)={rho_A:.3f} p={p_A:.4f}", flush=True)
    print(f"ρ_B(t2 vs 衰老签名序)={rho_B:.3f} p={p_B:.4f}", flush=True)
    sig_A, sig_B = p_A < 0.05, p_B < 0.05
    if sig_A and not sig_B:
        outcome = "support_explanation2_maturity_completion"
    elif sig_B and not sig_A:
        outcome = "support_explanation1_aging_speed"
    elif sig_A and sig_B:
        outcome = ("dual_significant_tendency_" +
                   ("A_maturity" if abs(rho_A) >= abs(rho_B) else "B_aging_speed"))
    else:
        outcome = "discriminator_inestimable_both_nonsig"
    print(f"OUTCOME = {outcome}", flush=True)

pd.DataFrame([{"outcome": outcome, "rho_A": rho_A, "p_A": p_A, "rho_B": rho_B, "p_B": p_B,
               "n_organs": len(usable), "exited_organs": ";".join(exited)}]
             ).to_csv(f"{OUT}/discriminator_outcome.csv", index=False)

# 判别器散点图（跨器官 t2 vs 两协变量）
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, col, title in [(axes[0], "cov_A_maturation", "t2 vs maturation timeline (A)"),
                           (axes[1], "cov_B_aging_rank", "t2 vs aging-signature rank (B)")]:
        ax.scatter(disc[col], disc["t2_midpoint_internal"], color="#3465a4", s=28)
        for _, r in disc.iterrows():
            ax.annotate(r["organ"], (r[col], r["t2_midpoint_internal"]),
                        fontsize=6, xytext=(3, 3), textcoords="offset points")
        ax.set_xlabel(title.split(" vs ")[1]); ax.set_ylabel("t2 CI midpoint (internal)")
        ax.set_title(title, fontsize=10)
    fig.suptitle(f"M3 discriminator — outcome: {outcome}", fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{OUT}/discriminator_scatter.png", dpi=150)
except Exception as e:  # noqa: BLE001
    print("plot skipped:", e, flush=True)

print("DONE", flush=True)
