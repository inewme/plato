# Muscle (Gastrocnemius) plateau-onset: leave-one-ANIMAL-out robustness
# (post-review registered, executed once; independent re-review M2).
#
# The preregistered kernel (dd82fc3, enc4_maturity_v1.py) fits the plateau on
# bundle-mean time courses with n = 2 animals x 2 sexes = 4 bundles per
# timepoint and a nucleus-level bootstrap; animal-level variance is not
# estimable at n = 2 and was flagged as such. This module stress-tests the
# delivered verdict (CI [0.833, 2.0], deltaBIC -12.9) by recomputing the fit
# after removing ONE ANIMAL (one (rep, sex) bundle) from ONE timepoint at a
# time: 7 timepoints x 4 animals = 28 refits. Grid, criteria and sign
# convention are inherited unchanged from the frozen kernel (breakpoint grid =
# interior timepoints x[1:-1] = 0.333-2.0 months; pass if deltaBIC <= -6;
# linear-vs-plateau BIC comparison identical formulas).
#
# Information ceiling: with 4 bundles/point, an LOO refit still pools 3
# bundles at the perturbed point and identical bundles elsewhere -- this is a
# sensitivity check of the verdict, NOT an independent replication. Reported
# as-is.
import os
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "m8_threshold_sensitivity")
os.makedirs(OUT, exist_ok=True)

X_M = {"PND_04": 0.133, "PND_10": 0.333, "PND_14": 0.467, "PND_25": 0.833,
       "PND_36": 1.2, "PNM_02": 2.0, "PNM_18": 18.0}
TPS = ["PND_04", "PND_10", "PND_14", "PND_25", "PND_36", "PNM_02", "PNM_18"]

fs = pd.read_csv(os.path.join(ROOT, "results", "m6_radar", "encode4_maturity", "func_scores.csv"))
mus = fs[fs.tissue == "Gastrocnemius"].copy()
print("gastrocnemius bundles:", len(mus), "| per-tp counts:", mus.groupby("timepoint").size().to_dict())

def fit_linear(x, y):
    A = np.vstack([np.ones_like(x), x]).T
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return b, A @ b

def fit_plateau(x, y, c):
    A = np.vstack([np.ones_like(x), np.minimum(x, c)]).T
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return b, A @ b

def bic(y, pred, k):
    n = len(y); ssr = float(np.sum((y - pred) ** 2))
    return n * np.log(max(ssr, 1e-12) / n) + k * np.log(n)

def plateau_fit(tp_means):
    """tp_means: dict timepoint -> bundle-mean func score. Returns (dbic, break, pass_flag)."""
    x = np.array([X_M[t] for t in TPS]); y = np.array([tp_means[t] for t in TPS])
    b1, p1 = fit_linear(x, y)
    best = (np.inf, None)
    for c in x[1:-1]:
        _, p2 = fit_plateau(x, y, c)
        b_ = bic(y, p2, 3)
        if b_ < best[0]:
            best = (b_, c)
    dbic = best[0] - bic(y, p1, 2)
    return dbic, best[1], bool(dbic <= -6)

full_means = mus.groupby("timepoint").func_score_mean.mean().to_dict()
dbic_full, brk_full, pass_full = plateau_fit(full_means)
print("full-data refit: dbic=%.2f break=%s pass=%s (frozen artifact: -12.9, 0.833, True)" % (dbic_full, brk_full, pass_full))

rows = [{"loo_scope": "full_data", "removed_timepoint": "", "removed_rep": "", "removed_sex": "",
         "dbic": round(dbic_full, 2), "break_months": brk_full, "plateau_supported": pass_full}]
for tp in TPS:
    sub = mus[mus.timepoint == tp]
    for (rep, sex), animal_rows in sub.groupby(["rep", "sex"]):
        means = {}
        for t in TPS:
            if t == tp:
                rest = sub[(sub.rep != rep) | (sub.sex != sex)]
                assert len(rest) == len(sub) - len(animal_rows)
                means[t] = float(rest.func_score_mean.mean())
            else:
                means[t] = full_means[t]
        dbic, brk, ok = plateau_fit(means)
        rows.append({"loo_scope": "leave_one_animal", "removed_timepoint": tp,
                     "removed_rep": rep, "removed_sex": sex,
                     "dbic": round(dbic, 2), "break_months": brk, "plateau_supported": ok})

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "muscle_animal_loo.csv"), index=False)

loo = df[df.loo_scope == "leave_one_animal"]
summary = {
    "n_loo_fits": len(loo),
    "dbic_min": float(loo.dbic.min()), "dbic_max": float(loo.dbic.max()),
    "dbic_median": float(loo.dbic.median()),
    "pass_frac": float(loo.plateau_supported.mean()),
    "break_values": sorted(loo.break_months.unique().tolist()),
    "break_within_delivered_ci_frac": float(((loo.break_months >= 0.833) & (loo.break_months <= 2.0)).mean()),
}
print(summary)
pd.DataFrame([summary]).to_csv(os.path.join(OUT, "muscle_animal_loo_summary.csv"), index=False)
