# M3 出图：17 器官 aging 轴逐年龄轨迹（雄性主推断 + 单转折拟合叠加）
# 输入 results/m3_atlas_batch/atlas_bulk_scores_per_sample.csv（kernel v3 产出）
# 输出 results/m3_atlas_batch/atlas_aging_trajectories.png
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
OUT = os.path.join(HERE, "..", "..", "results", "m3_atlas_batch")
sc = pd.read_csv(os.path.join(OUT, "atlas_bulk_scores_per_sample.csv"))

mains = sc[sc.sex == "M"]
order = (mains.groupby("organ")["aging_score"].mean()
         .sort_values(ascending=False).index.tolist())
ncol, nrow = 5, int(np.ceil(len(order) / 5))
fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.8 * nrow), squeeze=False)
for ax, organ in zip(axes.flat, order):
    g = mains[mains.organ == organ].sort_values("age_months")
    agg = g.groupby("age_months")["aging_score"].agg(["mean", "std", "count"])
    ax.errorbar(agg.index, agg["mean"], yerr=agg["std"], fmt="o", ms=3.5,
                capsize=2, color="#3465a4", lw=1)
    x = g["age_months"].values.astype(float)
    y = g["aging_score"].values.astype(float)
    lin = fit_flat_linear(x, y)
    f1 = fit_segmented(x, y, n_breaks=1)
    dbic1 = lin.bic - f1.bic
    xs = np.linspace(x.min(), x.max(), 200)
    if dbic1 >= 6:
        yy = (f1.coefs[0] + f1.coefs[1] * xs
              + f1.coefs[2] * np.maximum(xs - f1.breaks[0], 0))
        ax.plot(xs, yy, color="#c0392b", lw=1.4)
        tag = f"single-turn d={dbic1:.1f}"
    else:
        ax.plot(xs, lin.coefs[0] + lin.coefs[1] * xs, "--", color="gray", lw=1)
        tag = f"linear (d1={dbic1:.1f})"
    ax.set_title(f"{organ} — {tag}", fontsize=8.5)
    ax.tick_params(labelsize=7)
for ax in axes.flat[len(order):]:
    ax.axis("off")
fig.suptitle("GSE132040 bulk aging axis by organ (male, 10 age points 1-27m; "
             "red = supported single-turn, gray dashed = linear)", fontsize=11)
fig.tight_layout()
p = os.path.join(OUT, "atlas_aging_trajectories.png")
fig.savefig(p, dpi=150)
print("saved", p)
