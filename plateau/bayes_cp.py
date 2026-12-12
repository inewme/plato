"""转折点网格后验（change-point 敏感性分析）。

bcp/mcp 的纯 numpy 替代：断点取均匀先验、噪声方差取 Jeffreys 先验、
线性系数解析积分掉，断点后验 ∝ SSE(t)^{-(n - p)/2}。
用于与 bootstrap CI 交叉核对——两法一致才报"稳健"（计划 §五.2）。
"""

import numpy as np
from itertools import combinations

from .segmented import _ols, _segment_level_counts, candidate_breaks


def bayes_cp_posterior(x, y, n_breaks=2, min_levels=2, extra_grid=None):
    """返回断点网格组合及其（未归一化）对数后验质量。

    Returns
    -------
    grid : (n_combo, n_breaks) ndarray   每行的断点组合（升序）
    logpost : (n_combo,) ndarray         归一化后的对数后验
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    mids, ux = candidate_breaks(x)
    if extra_grid is not None:
        mids = np.unique(np.concatenate([mids, np.asarray(extra_grid, float)]))
        mids = mids[(mids >= ux[0]) & (mids <= ux[-1])]
    p = n_breaks + 2

    combos, logpost = [], []
    for combo in combinations(range(len(mids)), n_breaks):
        breaks = mids[list(combo)]
        if np.any(_segment_level_counts(ux, breaks) < min_levels):
            continue
        _, sse = _ols(x, y, breaks)
        # profile marginal likelihood: SSE^{-(n-p)/2}（β 积分掉、σ Jeffreys）
        logpost.append(-0.5 * (len(x) - p) * np.log(max(sse, 1e-300)))
        combos.append(breaks)

    if not combos:
        return np.empty((0, n_breaks)), np.array([])
    logpost = np.asarray(logpost)
    logpost -= logpost.max()
    return np.asarray(combos), logpost


def hpd_interval(grid, logpost, mass=0.95):
    """网格后验的最小覆盖区间（HPD）。逐断点边缘化后取分位区间。

    Returns
    -------
    (low, high) ndarray of shape (n_breaks,)；grid 为空时返回 None。
    """
    if len(grid) == 0:
        return None
    w = np.exp(logpost - logpost.max())
    total = w.sum()
    out = []
    for j in range(grid.shape[1]):
        t = grid[:, j]
        order = np.argsort(t)
        ts, ws = t[order], w[order] / total
        cdf = np.cumsum(ws)
        # 最小覆盖：滑动窗口找质量 >= mass 的最窄区间
        best = (ts[0], ts[-1])
        best_w = np.inf
        i0 = 0
        csum = 0.0
        for i1 in range(len(ts)):
            csum += ws[i1]
            while csum - ws[i0] >= mass:
                csum -= ws[i0]
                i0 += 1
            if csum >= mass:
                width = ts[i1] - ts[i0]
                if width < best_w:
                    best_w = width
                    best = (ts[i0], ts[i1])
        out.append(best)
    return np.asarray(out)
