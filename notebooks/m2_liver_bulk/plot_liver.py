# M2 出图：肝 bulk 两轴逐年龄轨迹 + 单转折拟合（收窄路线敏感性）
# 输入 results/m2_liver_bulk/liver_bulk_scores_per_sample.csv（kernel v6 产出）
# 输出 results/m2_liver_bulk/liver_bulk_trajectories.png
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from plateau.segmented import fit_segmented, fit_flat_linear  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "results", "m2_liver_bulk")
sc = pd.read_csv(os.path.join(OUT, "liver_bulk_scores_per_sample.csv"))

fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex="col")
panels = [("M", "func_score", "functional markers (44-gene set)"),
          ("M", "aging_score", "aging axis (300+300 gene set)"),
          ("F", "func_score", None), ("F", "aging_score", None)]
for ax, (sex, col, title) in zip(axes.flat, panels):
    g = sc[sc.sex == sex]
    agg = g.groupby("age_months")[col].agg(["mean", "std", "count"])
    ax.errorbar(agg.index, agg["mean"], yerr=agg["std"], fmt="o", ms=4,
                capsize=3, color="#3465a4", label="per-age mean ± SD")
    x = g.sort_values("age_months")["age_months"].values.astype(float)
    y = g.sort_values("age_months")[col].values.astype(float)
    lin = fit_flat_linear(x, y)
    f1 = fit_segmented(x, y, n_breaks=1)
    xs = np.linspace(x.min(), x.max(), 200)
    if f1.ok:
        b = f1.breaks
        yy = (f1.coefs[0] + f1.coefs[1] * xs
              + f1.coefs[2] * np.maximum(xs - b[0], 0))
        ax.plot(xs, yy, color="#c0392b", lw=1.5,
                label=f"1-break fit (dBIC={lin.bic - f1.bic:.1f})")
    else:
        ax.plot(xs, lin.coefs[0] + lin.coefs[1] * xs, "--", color="gray",
                label="linear")
    dbic3 = None
    f3 = fit_segmented(x, y, n_breaks=2)
    if f3.ok:
        dbic3 = lin.bic - f3.bic
    ax.set_title(f"{sex} / {col}" + (f" — {title}" if title else ""),
                 fontsize=10)
    ax.text(0.02, 0.03, f"ΔBIC(3-seg vs lin)={dbic3:.1f}" if dbic3 is not None
            else "3-seg: fit failed", transform=ax.transAxes, fontsize=8,
            color="#555555")
    ax.legend(fontsize=7, loc="upper left" if "func" in col else "lower right")
    ax.set_xlabel("age (months)")
for ax in axes[0, :]:
    ax.set_xlabel("")
fig.suptitle("GSE132040 liver bulk — plateau pilot (kernel v6, seed 20261211)", fontsize=11)
fig.tight_layout()
p = os.path.join(OUT, "liver_bulk_trajectories.png")
fig.savefig(p, dpi=150)
print("saved", p)
