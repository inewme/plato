"""连续分段线性回归（hinge 表示）。

模型：y = b0 + b1*x + b2*max(x-t1,0) + b3*max(x-t2,0) + ...（连续自动满足）
段斜率 = b1 起的前缀和：seg_k = b1 + sum_{j<=k} b_j。
转折点候选 = 相邻观测年龄水平的中点；每段须含至少 min_levels 个年龄水平。
主估计 = 网格 OLS + Nelder-Mead 连续细化（可选）。
"""

from itertools import combinations
from dataclasses import dataclass

import numpy as np


@dataclass
class SegmentedFit:
    n_breaks: int
    breaks: np.ndarray          # 点估计（内部使用；对外只输出 CI）
    coefs: np.ndarray           # [b0, b1, b2, ...]
    seg_slopes: np.ndarray      # 各段斜率，长度 = n_breaks + 1
    sse: float
    n_obs: int
    n_params: int
    resid_df: int
    bic: float
    ok: bool = True
    fail_reason: str = ""


def candidate_breaks(x):
    """相邻观测水平的中点作为断点候选网格。"""
    ux = np.unique(x)
    mids = (ux[:-1] + ux[1:]) / 2.0
    return mids, ux


def _design(x, breaks):
    cols = [np.ones_like(x), x]
    for t in breaks:
        cols.append(np.maximum(x - t, 0.0))
    return np.column_stack(cols)


def _ols(x, y, breaks):
    X = _design(x, breaks)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return beta, float(resid @ resid)


def seg_slopes(coefs):
    """hinge 系数 → 各段斜率（前缀和）。"""
    return np.cumsum(coefs[1:])


def _segment_level_counts(ux, breaks):
    """各段覆盖的年龄水平数：(-inf,t1) / [t1,t2) / ... / [tk,+inf)。"""
    edges = [-np.inf, *breaks, np.inf]
    return np.array([
        np.sum((ux >= edges[i]) & (ux < edges[i + 1])) for i in range(len(edges) - 1)
    ])


def _bic(sse, n, k):
    return n * np.log(max(sse, 1e-300) / n) + k * np.log(n)


def fit_segmented(x, y, n_breaks=2, min_levels=2, refine=True):
    """拟合 n_breaks 个转折点的连续分段线性模型。

    refine=True 时在网格最优解附近做 Nelder-Mead 连续细化；
    细化解若违反段最少水平数约束则回退网格解。
    样本不足或无合法网格组合时返回 ok=False。
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    mids, ux = candidate_breaks(x)
    p = n_breaks + 2

    if len(ux) < p + 1 or len(x) < p + 1:
        return SegmentedFit(n_breaks, np.array([]), np.array([]), np.array([]),
                            np.nan, len(x), p, 0, np.nan, False, "too_few_levels")

    best = None
    for combo in combinations(range(len(mids)), n_breaks):
        breaks = mids[list(combo)]
        if np.any(_segment_level_counts(ux, breaks) < min_levels):
            continue
        beta, sse = _ols(x, y, breaks)
        if best is None or sse < best[0]:
            best = (sse, beta, breaks)

    if best is None:
        return SegmentedFit(n_breaks, np.array([]), np.array([]), np.array([]),
                            np.nan, len(x), p, len(x) - p, np.nan, False,
                            "no_valid_grid")

    sse, beta, breaks = best

    if refine:
        lo, hi = float(ux[0]), float(ux[-1])

        def sse_of(t):
            t = np.sort(np.clip(t, lo, hi))
            if np.any(_segment_level_counts(ux, t) < min_levels):
                return 1e12
            return _ols(x, y, t)[1]

        if n_breaks == 1:
            x0 = np.array(breaks)
        else:
            x0 = np.array(breaks)
        res = _nelder_mead(sse_of, x0)
        t_ref = np.sort(np.clip(res, lo, hi))
        if np.all(_segment_level_counts(ux, t_ref) >= min_levels):
            b2, s2 = _ols(x, y, t_ref)
            if s2 <= sse:
                sse, beta, breaks = s2, b2, t_ref

    slopes = seg_slopes(beta)
    return SegmentedFit(n_breaks, np.asarray(breaks), beta, slopes, sse,
                        len(x), p, len(x) - p, _bic(sse, len(x), p))


def _nelder_mead(f, x0, max_iter=400, tol=1e-10):
    """极简 Nelder-Mead（避免引入 scipy 依赖的版本差异；纯 numpy）。"""
    n = len(x0)
    # 初始单纯形
    simplex = [np.array(x0, float)]
    for i in range(n):
        p = np.array(x0, float)
        p[i] = p[i] + 0.5 * (max(abs(p[i]), 1.0) or 1.0)
        simplex.append(p)
    vals = [f(p) for p in simplex]
    for _ in range(max_iter):
        order = np.argsort(vals)
        simplex = [simplex[i] for i in order]
        vals = [vals[i] for i in order]
        if abs(vals[-1] - vals[0]) < tol * (abs(vals[0]) + tol):
            break
        centroid = np.mean(simplex[:-1], axis=0)
        xr = centroid + (centroid - simplex[-1])
        fr = f(xr)
        if fr < vals[0]:
            xe = centroid + 2 * (centroid - simplex[-1])
            fe = f(xe)
            simplex[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            simplex[-1], vals[-1] = xr, fr
        else:
            xc = centroid + 0.5 * (simplex[-1] - centroid)
            fc = f(xc)
            if fc < vals[-1]:
                simplex[-1], vals[-1] = xc, fc
            else:
                for i in range(1, len(simplex)):
                    simplex[i] = simplex[0] + 0.5 * (simplex[i] - simplex[0])
                    vals[i] = f(simplex[i])
    return simplex[int(np.argmin(vals))]


def fit_flat_linear(x, y):
    """线性基线（0 转折点），供模型比较。"""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    beta, sse = _ols(x, y, [])
    p = 2
    return SegmentedFit(0, np.array([]), beta, seg_slopes(beta), sse,
                        len(x), p, len(x) - p, _bic(sse, len(x), p))
