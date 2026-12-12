# M4 GTEx 人类侧有界收尾：14 组织 aging 轴线性 vs 断点（预注册判定）
#
# 预注册：docs/m4_preregistration.md（commit 9096750，冻结，早于任何结果查看）
# 判据：docs/m2_method_registration.md §1/§2 整体沿用（冻结）
# 依据：docs/plan_amendment_v2.md §5 P1（跑完即关，不扩展）
# E3 预登记：成熟完成点 by design 不可估（无 <20 锚点，bin 宽 10 岁）——本跑批只测
#    成年期（24.5–74.5 岁）的 aging 轴结构，不估计任何成熟侧参数。
import importlib.util
import gzip
import os
import subprocess
import sys
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)

from plato_assets import (rank_score, plateau_verdict, hpd_interval,         # noqa: E402
                          bayes_cp_posterior, bootstrap_breaks, fit_segmented,
                          fit_flat_linear)

OUT = "/kaggle/working"
SEED = 20261211
N_BOOT = 4000
GCS = "https://storage.googleapis.com/adult-gtex"
print("plato_assets loaded:", len(plato_assets.AGING_HIGH), "aging_high,",
      len(plato_assets.AGING_LOW), "aging_low genes", flush=True)

# ---------------------------------------------------------------- 1. 注释表（v8 SampleAttributes + SubjectPhenotypes）
# 工程修复 v1：v8 SampleAttributesDS 无 AGE/SEX 列；年龄与性别在 SubjectPhenotypesDS
# （SUBJID/SEX/AGE，AGE 为 bin 字符串 "60-69"），SUBJID = SAMPID 前 15 位。
os.makedirs("/tmp/gtex", exist_ok=True)
ATTR = f"{GCS}/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
PHENO = f"{GCS}/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
attr_path, pheno_path = "/tmp/gtex/sample_attrs.txt", "/tmp/gtex/phenotypes.txt"
if not os.path.exists(attr_path):
    urllib.request.urlretrieve(ATTR, attr_path)
if not os.path.exists(pheno_path):
    urllib.request.urlretrieve(PHENO, pheno_path)
attrs = pd.read_csv(attr_path, sep="\t", low_memory=False)
pheno = pd.read_csv(pheno_path, sep="\t", low_memory=False)
print("sample attrs:", attrs.shape, "phenotypes:", pheno.shape, flush=True)
need = ["SAMPID", "SMTS", "SMTSD"]
missing = [c for c in need if c not in attrs.columns] + \
          [c for c in ["SUBJID", "SEX", "AGE"] if c not in pheno.columns]
if missing:
    print("FATAL missing columns:", missing)
    sys.exit(1)
BIN_MID = {"20-29": 24.5, "30-39": 34.5, "40-49": 44.5,
           "50-59": 54.5, "60-69": 64.5, "70-79": 74.5}
pheno = pheno[pheno["AGE"].isin(BIN_MID)].copy()
pheno["age_bin_mid"] = pheno["AGE"].map(BIN_MID)
print("AGE bins found:", sorted(pheno["AGE"].unique()), flush=True)
print("(prereg E3: no <20 bin in GTEx v8 — confirmed by design)", flush=True)
attrs = attrs[need].copy()
attrs["SUBJID"] = attrs["SAMPID"].astype(str).map(lambda s: "-".join(s.split("-")[:2]))
attrs = attrs.merge(pheno[["SUBJID", "SEX", "age_bin_mid"]], on="SUBJID", how="inner")
print("annotated samples (attrs x phenotypes):", len(attrs), flush=True)
if len(attrs) < 5000:
    print("FATAL: metadata join collapsed", flush=True)
    sys.exit(1)

# ---------------------------------------------------------------- 2. 组织面板（预注册 §3，SMTSD 精确值）
PANEL = [  # (organ, gct 文件 slug, SMTSD 精确值)
    ("liver",            "liver",                     "Liver"),
    ("lung",             "lung",                      "Lung"),
    ("muscle",           "muscle_skeletal",           "Muscle - Skeletal"),
    ("pancreas",         "pancreas",                  "Pancreas"),
    ("spleen",           "spleen",                    "Spleen"),
    ("heart",            "heart_left_ventricle",      "Heart - Left Ventricle"),
    ("kidney",           "kidney_cortex",             "Kidney - Cortex"),
    ("brain",            "brain_cortex",              "Brain - Cortex"),
    ("skin",             "skin_sun_exposed_lower_leg", "Skin - Sun Exposed (Lower Leg)"),
    ("small_intestine",  "small_intestine_terminal_ileum", "Small Intestine - Terminal Ileum"),
    ("whole_blood",      "whole_blood",               "Whole Blood"),
    ("adipose_subcut",   "adipose_subcutaneous",      "Adipose Tissue - Subcutaneous"),
    ("adipose_omentum",  "adipose_visceral_omentum",  "Adipose Tissue - Visceral (Omentum)"),
]
SMTSD_SET = {v for _, _, v in PANEL}
unknown = set(attrs["SMTSD"].unique()) - SMTSD_SET
print("SMTSD values outside panel (excluded by prereg):", sorted(unknown), flush=True)
for organ, _, smtsd in PANEL:
    n = int((attrs["SMTSD"] == smtsd).sum())
    print(f"  {organ:18s} {smtsd:38s} n={n}", flush=True)

# ---------------------------------------------------------------- 3. 基因集（大小写折叠）
ag_hi = [g.upper() for g in plato_assets.AGING_HIGH]
ag_lo = [g.upper() for g in plato_assets.AGING_LOW]
print("folded genesets: hi", len(set(ag_hi)), "lo", len(set(ag_lo)), flush=True)

# ---------------------------------------------------------------- 4. 逐组织评分
rows = []
cov_rows = []
for ti, (organ, gslug, smtsd) in enumerate(PANEL):
    fname = f"gene_tpm_2017-06-05_v8_{gslug}.gct.gz"
    url = f"{GCS}/bulk-gex/v8/rna-seq/tpms-by-tissue/{fname}"
    dst = f"/tmp/gtex/{fname}"
    if not os.path.exists(dst):
        subprocess.run(["wget", "-q", "-O", dst, url], check=True)
    meta_sub = attrs[attrs["SMTSD"] == smtsd].copy()
    print(f"\n===== {organ} ({gslug}): {len(meta_sub)} annotated samples =====", flush=True)

    # 分块读 gct，只保留目标基因
    # 工程修复 v3：gct 列结构为 id, Name, Description, <samples>；样本列名形如
    # 'GTEX-11DXY-0526-SM-5EGGQ'（SAMPID 为 'GTEX-11DXY-0526-SM5EGGQ'，SM 前多一个连字符），
    # 匹配时统一去 '-SM-'。
    chunks = []
    with gzip.open(dst, "rt") as f:
        f.readline()                                       # '#1.3'
        dims = f.readline().rstrip("\n")                   # '56200\t228...'
        cols = f.readline().rstrip("\n").split("\t")
        desc_i = cols.index("Description")
        samp_norm = [c.replace("-SM-", "SM") for c in cols[desc_i + 1:]]
        want_samples = set(meta_sub["SAMPID"].astype(str))
        keep = [i for i, c in enumerate(samp_norm) if c in want_samples]
        print(f"  gct dims={dims!r}, sample cols={len(samp_norm)}, matched={len(keep)}",
              flush=True)
        if len(keep) == 0:
            print("FATAL: no sample columns matched", flush=True)
            sys.exit(1)
        keep_cols = [0, desc_i] + [i + desc_i + 1 for i in keep]
        for ch in pd.read_csv(f, sep="\t", usecols=keep_cols, chunksize=20000,
                              header=None, index_col=0):
            ch.columns = ["Description"] + [samp_norm[i] for i in keep]
            sub = ch[ch["Description"].astype(str).str.upper().isin(set(ag_hi) | set(ag_lo))]
            if len(sub):
                chunks.append(sub)
    if not chunks:
        print("FATAL: no gene rows matched", flush=True)
        sys.exit(1)
    gm = pd.concat(chunks)
    gm = gm[~gm.index.duplicated()]
    symbols = gm["Description"].astype(str)
    gm = gm.drop(columns=["Description"]).astype(np.float32)
    gm.index = symbols.str.upper().values
    print("gene matrix:", gm.shape, "kept samples:", gm.shape[1], flush=True)
    cov_h = gm.index.map(lambda g: g.upper()).isin(set(ag_hi)).sum()
    cov_l = gm.index.map(lambda g: g.upper()).isin(set(ag_lo)).sum()
    cov_rows.append({"organ": organ, "geneset": "aging_high", "n_total": len(set(ag_hi)),
                     "n_found_folded": int(cov_h)})
    cov_rows.append({"organ": organ, "geneset": "aging_low", "n_total": len(set(ag_lo)),
                     "n_found_folded": int(cov_l)})
    if int(cov_h) < 0.5 * len(set(ag_hi)) or int(cov_l) < 0.5 * len(set(ag_lo)):
        print(f"WARNING {organ}: geneset coverage <50%", flush=True)

    mat_log = np.log2(gm.values.astype(np.float64) + 1.0)
    S = rank_score(mat_log, list(gm.index.astype(str)), ag_hi, ag_lo)
    smp = gm.columns.astype(str).tolist()
    smap = meta_sub.set_index("SAMPID").astype(str).to_dict("index")
    ok_rows = [(s, float(S[j])) for j, s in enumerate(smp) if s in smap and np.isfinite(S[j])]
    for s, sc in ok_rows:
        m = smap[s]
        rows.append({"organ": organ, "sample": s, "age_bin": m["age_bin_mid"],
                     "sex": "M" if m["SEX"] == "1" else "F",
                     "age_bin_mid": float(m["age_bin_mid"]), "aging_score": sc})
    del gm, mat_log, chunks
    print(f"{organ}: scored {len(ok_rows)} samples", flush=True)

scores = pd.DataFrame(rows)
scores.to_csv(f"{OUT}/m4_gtex_scores_per_sample.csv", index=False)
pd.DataFrame(cov_rows).to_csv(f"{OUT}/m4_gtex_geneset_coverage.csv", index=False)

# ---------------------------------------------------------------- 5. 判定（预注册 §4，冻结判据）
BIN_MIN_N = 3
def ci_reportable(lo, hi, ux, ci_max_frac_span=0.6, edge_margin_levels=1.0):
    """m2_method_registration §2 冻结判据：CI 过宽 / 贴端点 → 无法估计。"""
    span = float(ux[-1] - ux[0])
    edge_margin = edge_margin_levels * float(np.min(np.diff(ux))) if len(ux) > 1 else span
    touch = (lo <= ux[0] + edge_margin / 2 and hi >= ux[0]) or \
            (hi >= ux[-1] - edge_margin / 2 and lo <= ux[-1])
    wide = (hi - lo) > ci_max_frac_span * span
    return (not touch and not wide), {"touch_edge": bool(touch), "too_wide": bool(wide)}


def m4_verdict(x, y, seed):
    ux = np.unique(x)
    lin = fit_flat_linear(x, y)
    fit1 = fit_segmented(x, y, n_breaks=1)
    dbic1 = (lin.bic - fit1.bic) if fit1.ok else np.nan
    row = {"n_obs": len(x), "n_bins": len(ux),
           "lin_slope": round(float(lin.coefs[1]), 3),
           "delta_bic_1brk": round(dbic1, 1) if fit1.ok else np.nan,
           "single_turn": 0, "t_ci_low": np.nan, "t_ci_high": np.nan,
           "t_reportable": 0, "t_ci_flags": "", "boot_success": np.nan,
           "s1": np.nan, "s2": np.nan, "slope_ratio": np.nan,
           "delta_bic_2brk": np.nan}
    if len(ux) < 4:
        row["t_ci_flags"] = f"n_bins={len(ux)}<4"
        return row
    v2 = plateau_verdict(x, y, n_breaks=2, n_boot=N_BOOT, seed=seed)
    row["delta_bic_2brk"] = round(v2.delta_bic_vs_linear, 1)  # 仅记录，预注册 §4 不解释
    if not fit1.ok:
        row["t_ci_flags"] = f"fit1_failed:{fit1.fail_reason}"
        return row
    if dbic1 < 6.0:
        row["t_ci_flags"] = f"delta_bic_1brk={dbic1:.1f}<6 (near-linear)"
        return row
    row["single_turn"] = 1
    s1, s2 = fit1.seg_slopes[0], fit1.seg_slopes[1]
    row["s1"], row["s2"] = round(s1, 2), round(s2, 2)
    row["slope_ratio"] = round(s2 / s1, 3) if abs(s1) > 1e-12 else np.nan
    arrs_b, arrs_s, success, _ = bootstrap_breaks(x, y, n_boot=N_BOOT, n_breaks=1,
                                                  min_levels=2, seed=seed)
    row["boot_success"] = round(success, 3)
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


verdict_rows, dir_rows, bin_rows = [], [], []
for ti, (organ, _, _) in enumerate(PANEL):
    g = scores[scores.organ == organ]
    if len(g) == 0:
        verdict_rows.append({"organ": organ, "role": "main", "verdict": "no_data"})
        continue
    bc = g["age_bin_mid"].value_counts().sort_index()
    for b, n in bc.items():
        bin_rows.append({"organ": organ, "age_bin_mid": b, "n": int(n), "used": bool(n >= BIN_MIN_N)})
    keep_bins = sorted(b for b, n in bc.items() if n >= BIN_MIN_N)
    gg = g[g["age_bin_mid"].isin(keep_bins)]
    x, y = gg["age_bin_mid"].values.astype(float), gg["aging_score"].values.astype(float)
    rho, p = spearmanr(x, y)
    dir_rows.append({"organ": organ, "sex": "combined", "n": len(g),
                     "spearman_rho": round(float(rho), 3), "p_value": f"{p:.2e}",
                     "expected": "up", "pass": bool(rho > 0)})
    for sx in ("M", "F"):
        gs = g[g.sex == sx]
        if len(gs) >= 10:
            rho_s, p_s = spearmanr(gs["age_bin_mid"], gs["aging_score"])
            dir_rows.append({"organ": organ, "sex": sx, "n": len(gs),
                             "spearman_rho": round(float(rho_s), 3),
                             "p_value": f"{p_s:.2e}", "expected": "up",
                             "pass": bool(rho_s > 0)})
    print(f"\n===== verdict {organ}: n={len(g)}, used_bins={keep_bins} =====", flush=True)
    r = {"organ": organ, "role": "main"}
    r.update(m4_verdict(x, y, SEED + ti))
    verdict_rows.append(r)
    print(f"  d1={r['delta_bic_1brk']} single={r['single_turn']} "
          f"ci=[{r['t_ci_low']},{r['t_ci_high']}] rep={r['t_reportable']} "
          f"ratio={r['slope_ratio']} d2={r['delta_bic_2brk']} flags={r['t_ci_flags']}", flush=True)

vt = pd.DataFrame(verdict_rows)
vt.to_csv(f"{OUT}/m4_gtex_verdicts.csv", index=False)
pd.DataFrame(dir_rows).to_csv(f"{OUT}/m4_gtex_direction_sanity.csv", index=False)
pd.DataFrame(bin_rows).to_csv(f"{OUT}/m4_gtex_bin_counts.csv", index=False)
print("\n== verdicts ==", vt.to_string(index=False), flush=True)

n_lin = int(((vt["single_turn"] == 0) & (vt["t_reportable"] == 0)).sum())
n_brk = int((vt["single_turn"] == 1).sum())
n_rep = int((vt["t_reportable"] == 1).sum())
print(f"SUMMARY: near-linear/monotonic={n_lin}, 1-break candidates={n_brk}, "
      f"CI-reportable breakpoints={n_rep} (prereg E2 expected: mostly near-linear; "
      f"E3: maturation point inestimable by design)", flush=True)
print("DONE", flush=True)
