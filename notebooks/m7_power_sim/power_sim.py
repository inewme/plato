# M7 power simulation: minimum detectable effect (MDE) for the frozen gate
# (segmented regression, delta-BIC >= +6 vs linear null, per-sample unit)
# Mouse: GSE132040 male per-sample aging scores, 10 ages, n=4/age (M3 module).
# GTEx:  per-sample scores at 10-year bin mids, n>=BIN_MIN_N bins (M4 kernel unit).
# Injection: residual bootstrap from each unit's own linear fit; two structures:
#   knee  (1-break, plateau onset at mid-domain, terminal deviation = d*sigma)
#   bump  (2-break tent profile, peak height = d*sigma at mid-age)
# MDE_80 = smallest d (sigma units) with detection probability >= 0.80 (B=300/point).
# No verdict or criterion is changed; this quantifies what the gate could not see.
import os

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "results", "m7_power_sim")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261213)

def bic(y, pred, k):
    n = len(y); ssr = float(np.sum((y - pred) ** 2))
    return n * np.log(max(ssr, 1e-12) / n) + k * np.log(n)

def fit_linear(x, y):
    A = np.vstack([np.ones_like(x), x]).T
    b, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    return b, A @ b

def fit_seg(x, y, n_breaks):
    # continuous piecewise-linear, grid search over interior unique x
    ux = np.unique(x)
    cands = ux[1:-1] if len(ux) > 2 else np.array([])
    best = (np.inf, None)
    for c in cands:
        if n_breaks == 1:
            A = np.vstack([np.ones_like(x), x, np.maximum(0, x - c)]).T
        else:
            c2 = ux[ux > c]
            if len(c2) < 1: continue
            c2 = c2[0] if c2[0] != c else (c2[1] if len(c2) > 1 else None)
            if c2 is None: continue
            A = np.vstack([np.ones_like(x), x, np.maximum(0, x - c), np.maximum(0, x - c2)]).T
        b, *_ = np.linalg.lstsq(A, y, rcond=None)
        b_ = bic(y, A @ b, 2 + n_breaks)
        if b_ < best[0]: best = (b_, c if n_breaks == 1 else (c, c2))
    return best  # (bic, breakpoint)

def detect_power(x, resid, profile, gate, B=300):
    """detection probability at amplitude d (profile already scaled to d*sigma terminal)."""
    base = resid  # residual pool (centered)
    hits = 0
    for _ in range(B):
        e = rng.choice(base, size=len(base), replace=True)
        y = profile + e
        _, p_lin = fit_linear(x, y)
        bl = bic(y, p_lin, 2)
        b1, _ = fit_seg(x, y, 1)
        # M3/M4 convention: delta_bic = BIC(linear null) - BIC(structured); pass at >= +6
        if gate == 1:
            if (bl - b1) >= 6.0: hits += 1
        else:
            b2, _ = fit_seg(x, y, 2)
            if (bl - b2) >= 6.0: hits += 1
    return hits / B

def mde_for_unit(x, y, tb_frac=0.5, amps=(0.5, 1, 1.5, 2, 3, 4, 6), B=300):
    b0, p_lin = fit_linear(x, y)
    resid = y - p_lin
    resid = resid - resid.mean()
    sigma = float(np.std(resid, ddof=1))
    xmin, xmax = float(np.min(x)), float(np.max(x))
    tb = xmin + tb_frac * (xmax - xmin)
    xm = xmin + 0.5 * (xmax - xmin)
    out = {"sigma": round(sigma, 2), "n": len(x)}
    # knee profile: deviation grows linearly from tb to xmax, terminal = d*sigma
    knee_base = np.maximum(0, (x - tb) / (xmax - tb))
    # bump profile: tent peaking at mid-age, zero at xmin/xmax... use interior knots
    t1, t2 = xmin + 0.25 * (xmax - xmin), xmin + 0.75 * (xmax - xmin)
    bump_base = np.where(x <= xm,
                         np.maximum(0, (x - t1) / (xm - t1)),
                         np.maximum(0, (t2 - x) / (t2 - xm)))
    for gate, base, name in ((1, knee_base, "mde_knee_sigma"), (2, bump_base, "mde_bump_sigma")):
        mde = None
        curve = {}
        for d in amps:
            pw = detect_power(x, resid, d * sigma * base, gate, B=B)
            curve[d] = round(pw, 3)
            if pw >= 0.80 and mde is None:
                mde = d
        out[name] = mde
        out["power_" + ("knee" if gate == 1 else "bump") + "_d2"] = curve.get(2.0)
    return out

# ---------------------------------------------------------------- mouse M3
s = pd.read_csv(os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_bulk_scores_per_sample.csv"))
m = s[s.sex == "M"]
ORG_ORDER = ["BAT", "GAT", "MAT", "SCAT", "WBC", "bone", "brain", "heart", "kidney",
             "liver", "lung", "marrow", "muscle", "pancreas", "skin", "small_intestine", "spleen"]
rows = []
for organ in ORG_ORDER:
    g = m[m.organ == organ]
    x = g.age_months.values.astype(float)
    y = g.aging_score.values.astype(float)
    r = mde_for_unit(x, y)
    r.update({"module": "m3_mouse_bulk", "unit": organ})
    rows.append(r)
    print("mouse", organ, r, flush=True)
pd.DataFrame(rows)[["module", "unit", "n", "sigma", "mde_knee_sigma", "power_knee_d2",
                    "mde_bump_sigma", "power_bump_d2"]].to_csv(
    os.path.join(OUT, "mde_mouse_17organs.csv"), index=False)

# ---------------------------------------------------------------- GTEx M4
g4 = pd.read_csv(os.path.join(ROOT, "results", "m4_gtex", "m4_gtex_scores_per_sample.csv"))
BIN_MIN_N = 3  # M4 kernel frozen bin minimum (m4_gtex.py §5)
rows = []
for organ, g in g4.groupby("organ"):
    bc = g.age_bin_mid.value_counts()
    keep = sorted(b for b, n in bc.items() if n >= BIN_MIN_N)
    gg = g[g.age_bin_mid.isin(keep)]
    x = gg.age_bin_mid.values.astype(float)
    y = gg.aging_score.values.astype(float)
    r = mde_for_unit(x, y)
    r.update({"module": "m4_gtex", "unit": organ, "n_bins": len(keep)})
    rows.append(r)
    print("gtex", organ, r, flush=True)
pd.DataFrame(rows)[["module", "unit", "n", "n_bins", "sigma", "mde_knee_sigma",
                    "power_knee_d2", "mde_bump_sigma", "power_bump_d2"]].to_csv(
    os.path.join(OUT, "mde_gtex_13tissues.csv"), index=False)

print("DONE", flush=True)
