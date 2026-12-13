# Liver func plateau onset kernel v1 - GSE58827 (Gunewardena et al., PLOS ONE 2015)
# preregistration (results/m6_radar/sweep4_verdict.md item 2, frozen):
#   E1: func score rises with postnatal age then plateaus
#   E2: plateau-onset CI expected in the 0.5-1.5 month band (literature anchor 0.5-1.2 mo:
#       CYP activity PND15-25, albumin PND21-35)
#   E3: if onset CI lies later than 1.2 mo -> report as DIVERGENCE from literature anchor,
#       do not force reconciliation
# Frozen criteria (unchanged from M2/M6):
#   1-break segmented regression (fit_segmented n_breaks=1), delta_bic = BIC_linear - BIC_seg >= 6
#   supports break; bootstrap CI-only reporting (pair resampling at sample level, success >= 0.6;
#   CI touching range endpoints or width > 0.6 x span -> "inestimable"); NO bare point estimates.
# CALIBER DEVIATION (honest note, printed in log and report):
#   GEO processed data for GSE58827 ships FPKM only (GSE58827_FPKM.txt.gz), no counts.
#   rank_score depends only on within-sample ranks and >0 detection, both invariant to
#   monotone transforms, so the pipeline runs on FPKM directly instead of CP10K+log1p(counts).
#   FPKM gene-length normalization shifts ranks relative to CP10K counts -> results are
#   EXPLORATORY with caliber deviation, not directly comparable to count-based panels elsewhere.
# Metadata verified 2026-12-13 (local): 12 timepoints Day -2/0/1/3/5/10/15/20/25/30/45/60,
#   n=3 replicates each (=3/timepoint, meets >=3 gate), platform RNA-seq (Illumina GAIIx),
#   sex NOT annotated in GEO metadata (honest limitation, no male-first stratification possible).
import importlib.util
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

W = "/kaggle/working"
os.makedirs(f"{W}/out", exist_ok=True)
LOG = open(f"{W}/out/kernel_log.txt", "w")
def log(m):
    s = f"[{time.strftime('%H:%M:%S')}] {m}"
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()

log("== prereg ==")
log("E1: func rises with age then plateaus")
log("E2: onset CI expected in 0.5-1.5 mo band (anchor 0.5-1.2 mo)")
log("E3: onset CI later than 1.2 mo -> honest divergence report")
log("caliber deviation: FPKM-only (no counts); rank-based score, monotone-invariant; exploratory")

# ---------------------------------------------------------------- assets
_AP = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _AP)
_mod = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = _mod
_spec.loader.exec_module(_mod)
from plato_assets import (fit_segmented, fit_flat_linear, bootstrap_breaks,  # noqa: E402
                          rank_score, FUNCTIONAL_MARKERS)

SEED = 20261213
N_BOOT = 4000

# ---------------------------------------------------------------- download
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58827/suppl/"
       "GSE58827_FPKM.txt.gz")
FP = "/tmp/gse58827_fpkm.txt.gz"
if not os.path.exists(FP):
    subprocess.run(["wget", "-q", "-O", FP, URL], check=True)
log(f"downloaded {FP}: {os.path.getsize(FP)} bytes")

# ---------------------------------------------------------------- parse
# row1: rep1/rep2/rep3 x12; row2: timepoint labels (D-2, D0, ..., D60, leading spaces possible)
import gzip
with gzip.open(FP, "rt") as f:
    rep_row = f.readline().rstrip("\n").split("\t")
    tp_row = f.readline().rstrip("\n").split("\t")
    genes, vals = [], []
    for ln in f:
        p = ln.rstrip("\n").split("\t")
        genes.append(p[0])
        vals.append(p[1:])
log(f"table: {len(genes)} genes x {len(vals[0])} sample columns")
assert len(rep_row) == 37 and len(tp_row) == 37, (len(rep_row), len(tp_row))
tps = [t.strip() for t in tp_row[1:]]
reps = rep_row[1:]
assert len(tps) == 36, len(tps)
tp_counts = pd.Series(tps).value_counts()
log("timepoints x reps:\n" + tp_counts.to_string())
assert (tp_counts == 3).all(), "expected 3 replicates per timepoint"

fpkm = np.array(vals, dtype=np.float64)
genes = np.array([g.strip() for g in genes])
log(f"fpkm matrix: {fpkm.shape}")

# month ages: D-2 = gestational day 17.5 approx -> age = -2/30.437 months
DAYS = {"D-2": -2, "D0": 0, "D1": 1, "D3": 3, "D5": 5, "D10": 10, "D15": 15,
        "D20": 20, "D25": 25, "D30": 30, "D45": 45, "D60": 60}
ages = np.array([DAYS[t] / 30.437 for t in tps])
log("age months: " + "; ".join(f"{t}={DAYS[t]/30.437:.3f}" for t in DAYS))

# ---------------------------------------------------------------- geneset coverage
idx = set(genes.tolist())
func_genes = list(FUNCTIONAL_MARKERS)
n_hit = sum(g in idx for g in func_genes)
miss = [g for g in func_genes if g not in idx]
log(f"functional_markers coverage: {n_hit}/{len(func_genes)}; missing: {miss}")
pd.DataFrame({"geneset": ["functional_markers"], "n_total": [len(func_genes)],
              "n_found": [n_hit]}).to_csv(f"{W}/out/geneset_coverage.csv", index=False)
if n_hit < 0.8 * len(func_genes):
    log("FATAL: functional marker coverage <80% -> abort")
    LOG.close()
    sys.exit(1)

# ---------------------------------------------------------------- scoring (FPKM caliber)
# panel detection per sample (FPKM>0) - honest ndet distribution
panel_idx = np.array([i for i, g in enumerate(genes) if g in set(func_genes)], dtype=int)
det_mat = fpkm > 0
panel_det = det_mat[panel_idx].sum(axis=0)
log(f"panel-detected genes per sample: min={panel_det.min()} max={panel_det.max()} "
    f"median={np.median(panel_det)}")
det_dist = pd.DataFrame({"sample_col": [f"{t}_{r}" for t, r in zip(tps, reps)],
                         "timepoint": tps, "panel_detected": panel_det})
det_dist.to_csv(f"{W}/out/panel_detection_per_sample.csv", index=False)

s_func = rank_score(fpkm, genes, func_genes, None)
# honest NaN policy: if panel detection <5 the rank_score returns 0 by design;
# force NaN and record (consistent with joint-kernel caliber)
low_det = panel_det < 5
if low_det.any():
    log(f"WARNING {int(low_det.sum())} samples with panel detection <5 -> score forced NaN")
s_func = np.where(low_det, np.nan, s_func)

per = pd.DataFrame({"sample_col": [f"{t}_{r}" for t, r in zip(tps, reps)],
                    "timepoint": tps, "age_months": ages,
                    "func_score": s_func, "panel_detected": panel_det})
per.to_csv(f"{W}/out/liver_dev_per_sample.csv", index=False)
log("per-sample scores written; n_valid=" + str(int(np.sum(~np.isnan(s_func)))))

from scipy.stats import spearmanr  # noqa: E402
rho, pv = spearmanr(ages, s_func, nan_policy="omit")
log(f"E1 direction check: spearman(age, func) rho={rho:.3f} p={pv:.2e} "
    f"(expected positive then flatten)")

tpm = (per.groupby("timepoint", sort=False)
          .agg(age_months=("age_months", "first"), n=("func_score", "size"),
               func_mean=("func_score", "mean"), func_sd=("func_score", "std"))
          .reset_index())
tpm.to_csv(f"{W}/out/liver_dev_tp_means.csv", index=False)
log("== per-timepoint func (mean +/- sd) ==")
log(tpm.to_string(index=False))

# ---------------------------------------------------------------- 1-break verdict (frozen)
success = np.nan
lo = hi = np.nan
sl_ci = None
ok = ~np.isnan(s_func)
x = ages[ok]
y = s_func[ok].astype(float)
ux = np.unique(x)
span = float(ux[-1] - ux[0])
gap = float(np.min(np.diff(ux)))

lin = fit_flat_linear(x, y)
seg = fit_segmented(x, y, n_breaks=1, min_levels=2, refine=True)
log(f"linear BIC={lin.bic:.2f}; 1-break BIC={seg.bic:.2f}")
if not seg.ok:
    verdict, delta_bic = "inestimable:fit_failed:" + seg.fail_reason, np.nan
else:
    delta_bic = lin.bic - seg.bic
    log(f"delta_bic={delta_bic:.2f} (>=6 supports break)")

    if delta_bic < 6:
        verdict = "no_breakpoint_supported"
    else:
        brk_s, slope_s, success, n_ok = bootstrap_breaks(
            x, y, n_boot=N_BOOT, n_breaks=1, min_levels=2, seed=SEED)
        log(f"bootstrap success={success:.3f} ({n_ok}/{N_BOOT})")
        if success < 0.6:
            verdict = f"inestimable:boot_success={success:.2f}<0.6"
        elif len(brk_s[0]) == 0:
            verdict = "inestimable:no_boot_samples"
        else:
            lo, hi = (float(np.percentile(brk_s[0], 2.5)),
                      float(np.percentile(brk_s[0], 97.5)))
            touch_edge = (lo <= ux[0] + gap / 2 and hi >= ux[0]) or \
                         (hi >= ux[-1] - gap / 2 and lo <= ux[-1])
            too_wide = (hi - lo) > 0.6 * span
            sl_ci = [(float(np.percentile(slope_s[k], 2.5)),
                      float(np.percentile(slope_s[k], 97.5))) for k in range(2)]
            log(f"seg1 slope CI=({sl_ci[0][0]:.3g},{sl_ci[0][1]:.3g}); "
                f"seg2 slope CI=({sl_ci[1][0]:.3g},{sl_ci[1][1]:.3g})")
            if touch_edge or too_wide:
                verdict = (f"inestimable:edge_touch={touch_edge} too_wide={too_wide} "
                           f"ci=({lo:.3f},{hi:.3f})")
                log(f"onset CI [{lo:.3f},{hi:.3f}] months -> {verdict}")
            else:
                verdict = "onset_estimated"
                log(f"PLATFORM ONSET CI = [{lo:.3f}, {hi:.3f}] months "
                    f"(point estimate withheld per frozen criteria)")

ci_row = {"verdict": verdict,
          "delta_bic_vs_linear": (round(float(delta_bic), 2) if not np.isnan(delta_bic) else np.nan),
          "boot_success": (round(float(success), 3) if not np.isnan(success) else np.nan),
          "onset_ci_low_months": lo, "onset_ci_high_months": hi,
          "seg1_slope_ci": (f"({sl_ci[0][0]:.3g},{sl_ci[0][1]:.3g})" if sl_ci else "NA"),
          "seg2_slope_ci": (f"({sl_ci[1][0]:.3g},{sl_ci[1][1]:.3g})" if sl_ci else "NA"),
          "n_boot": N_BOOT, "n_samples": int(ok.sum()),
          "reps_per_tp": 3, "caliber": "FPKM_rank_exploratory"}
pd.DataFrame([ci_row]).to_csv(f"{W}/out/liver_dev_plateau_ci.csv", index=False)
log("== verdict row ==\n" + str(ci_row))

# ---------------------------------------------------------------- E2/E3 relation to anchor
if verdict == "onset_estimated":
    band_lo, band_hi = 0.5, 1.5
    anchor_hi = 1.2
    if lo >= band_lo and hi <= band_hi:
        rel = "E2_hit: CI inside 0.5-1.5mo band"
    elif lo > band_hi:
        rel = "E2_miss: CI entirely later than 1.5mo band"
    elif hi < band_lo:
        rel = "E2_early: CI entirely before 0.5mo"
    else:
        rel = "E2_partial: CI overlaps 0.5-1.5mo band"
    if lo > anchor_hi:
        rel += "; E3: DIVERGENCE from literature anchor (CI entirely >1.2mo) - reported honestly"
    else:
        rel += "; E3: no divergence (CI overlaps anchor band <=1.2mo)"
    log(rel)
else:
    log(f"E2/E3 not evaluable under frozen criteria: {verdict}")

# ---------------------------------------------------------------- figure (no fit line: CI-only discipline)
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

fig, ax = plt.subplots(figsize=(8.5, 5))
ax.axvspan(0.5, 1.2, color="0.85", zorder=0, label="literature anchor 0.5-1.2 mo")
ax.errorbar(tpm.age_months, tpm.func_mean, yerr=tpm.func_sd, fmt="o-", capsize=3,
            color="C0", label="GSE58827 liver func (mean +/- SD, n=3/tp)")
if verdict == "onset_estimated":
    ax.axvspan(lo, hi, color="C1", alpha=0.35, label=f"bootstrap onset CI [{lo:.2f},{hi:.2f}] mo")
ax.set_xlabel("age (months)  [D-2 = GD17.5]")
ax.set_ylabel("liver func rank_score (FPKM caliber, exploratory)")
ax.set_title("GSE58827 liver development: func score trajectory (1-break, CI-only)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{W}/out/figure.png", dpi=150)
log("ALL DONE")
LOG.close()
