# SI figure S1: the two wing-level measured intervals — raw points + display piecewise fit + frozen CI bands.
# (pre-submission SI item 2 of 3, registered since round 1; data = existing artifacts, no refitting of verdicts:
#  display fits use the frozen breakpoint-grid least-squares choice and are annotated as display-only;
#  the delivered CIs come verbatim from the frozen kernel artifacts.)
# Inputs: results/m6_radar/encode4_maturity/{func_scores.csv, plateau_onset_point.csv, plateau_onset_ci.csv}
#         results/m6_radar/liver_dev/{liver_dev_per_sample.csv, liver_dev_tp_means.csv, liver_dev_plateau_ci.csv}
# Output: results/figures/figS1_wing_ci.png (300 dpi) -> copied to docs/eLife/SI/figS1_wing_ci.png
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FIGDIR = os.path.join(ROOT, "results", "figures")
os.makedirs(FIGDIR, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "savefig.dpi": 300, "figure.dpi": 150})

def piecewise_display(x, y, grid_lo, grid_hi, n_grid=200):
    """Display-only 1-break least-squares fit on the frozen interior-grid convention.
    Returns (break, y_hat_fn, dbic) with BIC computed as in the frozen kernels
    (2-segment vs linear, same variance assumption) — annotation use only."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    best = None
    for b in np.linspace(grid_lo, grid_hi, n_grid):
        X = np.column_stack([np.ones_like(x), x, np.maximum(0, x - b)])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        rss = np.sum((y - X @ coef) ** 2)
        k = 3
        bic = len(y) * np.log(max(rss, 1e-12)) + k * np.log(len(y))
        if best is None or bic < best[0]:
            best = (bic, b, coef)
    # linear null
    X0 = np.column_stack([np.ones_like(x), x])
    c0, *_ = np.linalg.lstsq(X0, y, rcond=None)
    rss0 = np.sum((y - X0 @ c0) ** 2)
    bic0 = len(y) * np.log(max(rss0, 1e-12)) + 2 * np.log(len(y))
    bic_best, b, coef = best
    def f(qs):
        qs = np.asarray(qs, float)
        return coef[0] + coef[1] * qs + coef[2] * np.maximum(0, qs - b)
    return b, f, bic0 - bic_best  # positive => structure supported (bulk-module convention)

fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.9))

# ---- Panel A: ENCODE4 gastrocnemius (descriptive grade; grid-censored one-sided CI) ----
fs = pd.read_csv(os.path.join(ROOT, "results", "m6_radar", "encode4_maturity", "func_scores.csv"))
g = fs[fs.tissue == "Gastrocnemius"].copy()
tp_x = {"PND_04": 0.133, "PND_10": 0.333, "PND_14": 0.467, "PND_25": 0.833,
        "PND_36": 1.200, "PNM_02": 2.000, "PNM_18": 18.000}
g["x"] = g.timepoint.map(tp_x)
agg = g.groupby("x")["func_score_mean"].agg(["mean", "sem"])
ax = axes[0]
ax.errorbar(agg.index, agg["mean"], yerr=agg["sem"], fmt="o", ms=4, lw=0,
            color="#2a9d8f", ecolor="#8fd3cd", elinewidth=1, capsize=2, label="bundle mean ± SEM (36 bundles/point)")
bA, fA, dbA = piecewise_display(agg.index.values, agg["mean"].values, 0.333, 2.0)
xs = np.linspace(0.133, 2.0, 300)
ax.plot(xs, fA(xs), "--", lw=1.0, color="#c0392b",
        label="display fit (1-brk, frozen grid; break %.2f mo, ΔBIC %.1f display-only)" % (bA, dbA))
ax.axvspan(0.833, 2.0, color="#b23a48", alpha=0.12,
           label="delivered plateau-onset CI [0.833, ≤ 2.0] mo (grid-censored ceiling; bootstrap pass 100%)")
ax.set_xscale("log")
ax.set_xticks([0.133, 0.333, 0.833, 1.2, 2.0, 18.0])
ax.set_xticklabels(["P4\n(0.13)", "P10\n(0.33)", "P25\n(0.83)", "P36\n(1.2)", "2", "18"])
ax.minorticks_off()
ax.set_xlabel("postnatal age (months, log scale)")
ax.set_ylabel("func panel score (bundle level)")
ax.set_title("(A) Muscle — ENCODE4 snRNA, gastrocnemius (descriptive grade;\n"
             "ΔBIC −12.9, descending-to-plateau shape)")
ax.legend(fontsize=6, loc="upper right", frameon=False)

# ---- Panel B: liver development GSE58827 (exploratory; FPKM-based) ----
ps = pd.read_csv(os.path.join(ROOT, "results", "m6_radar", "liver_dev", "liver_dev_per_sample.csv"))
lt = pd.read_csv(os.path.join(ROOT, "results", "m6_radar", "liver_dev", "liver_dev_tp_means.csv"))
ax = axes[1]
pre = ps[ps.age_months < 0]
ax.scatter(pre.age_months, pre.func_score, s=8, color="#7f8c8d", label="per-sample scores (GD17.5, prenatal)")
post = ps[ps.age_months >= 0]
ax.scatter(post.age_months, post.func_score, s=8, color="#2a9d8f", label="per-sample scores (postnatal)")
ax.plot(lt.age_months, lt.func_mean, "-", lw=1.0, color="#26334a", alpha=0.6, label="timepoint mean (n = 3/point)")
bB, fB, dbB = piecewise_display(ps.age_months.values, ps.func_score.values, 0.033, 2.0)
xs = np.linspace(0.0, 1.971, 300)
ax.plot(xs, fB(xs), "--", lw=1.0, color="#c0392b",
        label="display fit (1-brk, frozen grid; break %.2f mo, ΔBIC %.1f display-only)" % (bB, dbB))
ax.axvspan(0.016, 0.411, color="#b23a48", alpha=0.12,
           label="delivered plateau-onset CI [0.016, 0.411] mo (ΔBIC vs linear 85.9, bootstrap 1.0; exploratory)")
ax.set_xlabel("postnatal age (months; D−2 = GD17.5 prenatal reference)")
ax.set_ylabel("func panel score (per sample, FPKM-rank)")
ax.set_title("(B) Liver — GSE58827 development series (exploratory;\nFPKM-based pipeline deviation registered)")
ax.legend(fontsize=6, loc="lower left", frameon=False)

fig.suptitle("Wing-level measured intervals: raw measurements + display piecewise fits + delivered CIs\n"
             "(CIs verbatim from frozen kernel artifacts; display fits are for visualization only)", fontsize=9)
fig.tight_layout(rect=[0, 0, 1, 0.92])
out = os.path.join(FIGDIR, "figS1_wing_ci.png")
fig.savefig(out)
plt.close(fig)
print("figS1 saved", out, flush=True)
