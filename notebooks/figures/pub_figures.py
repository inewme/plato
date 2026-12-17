# 出版级图三张（项3/4/5）：M3 17 器官轨迹阵列 / 肝组成效应分解 / M4 GTEx 13 组织阵列
# 输入：results/ 既有 CSV（不改任何判定）；输出：results/figures/*.png（300 dpi）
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

# ---------------------------------------------------------------- Fig 1: M3 17 器官轨迹（雄性主推断）
s = pd.read_csv(os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_bulk_scores_per_sample.csv"))
m = s[s.sex == "M"]
VERD = pd.read_csv(os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_structure_verdicts.csv"))
VERD_M = VERD[VERD.sex == "M"].set_index("organ")
ORG_ORDER = ["BAT", "GAT", "MAT", "SCAT", "WBC", "bone", "brain", "heart", "kidney",
             "liver", "lung", "marrow", "muscle", "pancreas", "skin", "small_intestine", "spleen"]
LBL = {"WBC": "whole blood", "small_intestine": "small intestine"}
fig, axes = plt.subplots(3, 6, figsize=(11, 5.2), sharex=True)
axes = axes.ravel()
for ax, organ in zip(axes, ORG_ORDER):
    g = m[m.organ == organ]
    agg = g.groupby("age_months")["aging_score"].agg(["mean", "sem", "count"])
    ax.errorbar(agg.index, agg["mean"], yerr=agg["sem"], fmt="o-", ms=3, lw=1,
                color="#3465a4", ecolor="#9db8d9", capsize=2)
    slope, inter = np.polyfit(g.age_months, g.aging_score, 1)
    xs = np.array([agg.index.min(), agg.index.max()])
    ax.plot(xs, inter + slope * xs, "--", lw=0.8, color="#c0392b")
    dbic = VERD_M.loc[organ, "delta_bic_1brk"]
    tag = f" (ΔBIC {dbic:g})"
    if organ == "liver":
        tag += ", 1-break, exploratory"
    ax.set_title(LBL.get(organ, organ) + tag,
                 fontweight="bold" if organ == "liver" else "normal", fontsize=8)
axes[13].set_xlabel("age (months)"); axes[0].set_ylabel("aging-axis score")
for ax in axes[12:]:
    ax.set_xlabel("age (months)")
for ax in (axes[0], axes[6], axes[12]):
    ax.set_ylabel("aging-axis score")
axes[-1].axis("off")
fig.suptitle("Mouse bulk aging-axis trajectories, 17 organs (male, GSE132040, n=4/age; "
             "red dashed = linear fit; panel titles = ΔBIC(1-brk vs linear), pass at ≥6: liver only, exploratory)",
             fontsize=9)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(FIGDIR, "fig1_m3_17organ_trajectories.png"))
plt.close(fig)
print("fig1 saved", flush=True)

# ---------------------------------------------------------------- Fig 2: 肝组成效应分解（细胞类型 func 轨迹）
ct = pd.read_csv(os.path.join(ROOT, "results", "m3_func_desc", "liver_celltype_func_by_age.csv"))
bulk = pd.read_csv(os.path.join(ROOT, "results", "m2_liver_bulk", "liver_bulk_scores_per_sample.csv"))
bulk_col = "aging_score" if "aging_score" in bulk.columns else bulk.columns[-1]
fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
ax = axes[0]
agg = bulk.groupby("age_months")["func_score"].agg(["mean", "sem"])
ax.errorbar(agg.index, agg["mean"], yerr=agg["sem"], fmt="s-", ms=4, lw=1.2,
            color="#4d4d4d", capsize=2)
ax.set_title("(A) Liver bulk func score\n(no monotonic trend; oscillates ~12k, M2 dev#10)")
ax.set_xlabel("age (months)"); ax.set_ylabel("func score")
ax = axes[1]
palette = {"hepatocyte": "#2a9d8f", "Kupffer cell": "#c0392b", "NK cell": "#8e44ad"}
for celltype, g in ct.groupby("cell_type"):
    g = g.sort_values("age_m")
    c = palette.get(celltype, "#7f8c8d")
    lw = 1.8 if celltype in palette else 0.8
    a = 1.0 if celltype in palette else 0.45
    if len(g) >= 4:
        ax.plot(g.age_m, g.func_mean, "o-", ms=3, lw=lw, color=c, alpha=a, label=celltype)
    else:
        # sparse series: markers only, no implied continuity
        ax.plot(g.age_m, g.func_mean, "o", ms=4, color=c, alpha=a, label=celltype)
ax.set_yscale("symlog", linthresh=100)
ax.axhline(0, color="#bbbbbb", lw=0.6)
ax.set_title("(B) Per-cell-type func score (hepatocyte flat;\nKupffer/NK drop — cell decline masked at bulk level)")
ax.set_xlabel("age (months)"); ax.set_ylabel("func score (symlog)")
# R6.2 (fourth-round review E5 pass): legend was anchored to panel B at (0.0, -0.14), overlapping the
# B-panel x-axis title; moved to a figure-level legend in a reserved bottom margin band.
fig.suptitle("Aging-func signal is cell-type-specific: hepatocyte flat, Kupffer/NK drop; "
             "bulk func shows no net decline (male)", fontsize=9)
handles, labels = ax.get_legend_handles_labels()
fig.tight_layout(rect=[0, 0.10, 1, 0.92])
fig.legend(handles, labels, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 0.008),
           frameon=False, fontsize=7)
fig.savefig(os.path.join(FIGDIR, "fig2_liver_composition_pair.png"))
plt.close(fig)
print("fig2 saved", flush=True)

# ---------------------------------------------------------------- Fig 3: M4 GTEx 13 组织阵列
# N4 (second-round review) redraw: the PNG had silently dropped the 74.5 bin (all 13 tissues have
# n>=4 there and the M4 fits used all six bins, verdicts n_bins=6) - points now show all six bins;
# kidney 24.5 (n=1) displayed as open marker, excluded from the fit line (BIN_MIN_N=3 discipline).
g4 = pd.read_csv(os.path.join(ROOT, "results", "m4_gtex", "m4_gtex_scores_per_sample.csv"))
V4 = pd.read_csv(os.path.join(ROOT, "results", "m4_gtex", "m4_gtex_verdicts.csv")).set_index("organ")
order = (g4.groupby("organ")["aging_score"].mean().sort_values().index.tolist())
fig, axes = plt.subplots(3, 5, figsize=(11, 5.2), sharex=True)
axes = axes.ravel()
MID = [24.5, 34.5, 44.5, 54.5, 64.5, 74.5]
for ax, organ in zip(axes, order):
    g = g4[g4.organ == organ]
    agg = g.groupby("age_bin_mid")["aging_score"].agg(["mean", "sem", "count"])
    solid = agg[agg["count"] >= 3]
    hollow = agg[agg["count"] < 3]
    ax.errorbar(solid.index, solid["mean"], yerr=solid["sem"], fmt="o-", ms=3, lw=1,
                color="#2c7fb8", ecolor="#a6cee3", capsize=2)
    if len(hollow):
        ax.errorbar(hollow.index, hollow["mean"], yerr=hollow["sem"], fmt="o", ms=4,
                    mfc="white", mec="#2c7fb8", ecolor="#a6cee3", capsize=2)
    fit_src = g[g.age_bin_mid.isin(solid.index)]
    slope, inter = np.polyfit(fit_src.age_bin_mid, fit_src.aging_score, 1)
    xs = np.array([24.5, 74.5])
    ax.plot(xs, inter + slope * xs, "--", lw=0.8, color="#c0392b")
    dbic = V4.loc[organ, "delta_bic_1brk"]
    ax.set_title(f"{organ.replace('_', ' ')} (ΔBIC {dbic:g})", fontsize=8)
    ax.set_xticks(MID[::2])
for ax in axes[10:]:
    ax.set_xlabel("age bin midpoint (years)")
for ax in (axes[0], axes[5], axes[10]):
    ax.set_ylabel("aging-axis score")
for ax in axes[len(order):]:
    ax.axis("off")
# R6.1 (fourth-round review E5 pass): the previous suptitle (~250 chars) was clipped at both figure
# edges; details live in the manuscript figure caption, so the suptitle is kept to one short line.
fig.suptitle("Human adult aging-axis trajectories, 13 GTEx tissues "
             "(24.5-74.5 y, six 10-year bins; 13/13 near-linear, ΔBIC_1brk < 6)", fontsize=9)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIGDIR, "fig3_m4_gtex_13tissue_trajectories.png"))
plt.close(fig)
print("fig3 saved", flush=True)
print("DONE", flush=True)
