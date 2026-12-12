"""plato_assets：plateau 模块 + 肝基因集的单文件 utility kernel。

【生成物，勿手改】由 plato 仓库 notebooks/m2_assets_kernel/gen_assets.py 生成：
- plateau/scoring_reuse.py, segmented.py, bayes_cp.py, inference.py 平铺拼接
  （内部相对导入已去除——同模块内定义直接可见）
- 肝基因集来自 axis2 kaggle_closedloop/results/liver_axes/genesets_liver/
  （stage 2 锁定交付物，只读复用，计划 §九）

修改共享实现须经 axis2 侧评审+用户批准；plateau 模块更新后须重新生成本文件并 push。
"""


# ========================================================================
# from plateau/scoring_reuse.py
# ========================================================================
import numpy as np


def norm_log(mat):
    """CP10K + log1p。输入 genes × samples 计数矩阵。"""
    mat = np.asarray(mat, dtype=np.float64)
    lib = np.maximum(mat.sum(axis=0), 1)
    return np.log1p(mat / lib * 1e4).astype(np.float32)


def rank_score(mat_log, gene_names, hi, lo=None):
    """singscore 型列内秩评分：hi 集秩均值 − lo 集秩均值（各减秩中心）。

    检测数（>0 表达）<5 的集合计 0（阶段 2 定稿口径）；全基因零检测计 NaN。
    """
    gene_names = list(gene_names)
    if len(gene_names) != mat_log.shape[0]:
        raise ValueError(f"gene_names ({len(gene_names)}) != matrix rows "
                         f"({mat_log.shape[0]}); matrix must be genes x samples")
    hi_set, lo_set = set(hi), set(lo or [])
    hi_idx = np.array([i for i, g in enumerate(gene_names) if g in hi_set], dtype=int)
    lo_idx = np.array([i for i, g in enumerate(gene_names) if g in lo_set], dtype=int)
    out = np.empty(mat_log.shape[1])
    for j in range(mat_log.shape[1]):
        v = mat_log[:, j]
        det = v > 0
        ndet = int(det.sum())
        if ndet == 0:
            out[j] = np.nan
            continue
        order = np.argsort(v[det], kind="stable")
        rr = np.empty(ndet, dtype=np.float32)
        rr[order] = np.arange(1, ndet + 1, dtype=np.float32)
        ranks = np.full(len(v), np.nan, dtype=np.float32)
        ranks[det] = rr
        center = (ndet + 1) / 2
        s_hi = s_lo = 0.0
        if len(hi_idx):
            hd = det[hi_idx]
            if hd.sum() >= 5:
                s_hi = float(np.mean(ranks[hi_idx][hd])) - center
        if len(lo_idx):
            ld = det[lo_idx]
            if ld.sum() >= 5:
                s_lo = float(np.mean(ranks[lo_idx][ld])) - center
        out[j] = s_hi - s_lo
    return out

# ========================================================================
# from plateau/segmented.py
# ========================================================================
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

# ========================================================================
# from plateau/bayes_cp.py
# ========================================================================
import numpy as np
from itertools import combinations

# (moved to single-module scope)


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

# ========================================================================
# from plateau/inference.py
# ========================================================================
from dataclasses import dataclass

import numpy as np

# (moved to single-module scope)


@dataclass
class PlateauVerdict:
    verdict: str
    break_ci: dict            # {"t1": (lo,hi), "t2": (lo,hi)}，仅可估计侧存在
    slope_ci: dict            # 各段斜率的 bootstrap CI
    boot_success: float
    n_boot_done: int
    delta_bic_vs_linear: float
    reasons: list


def bootstrap_breaks(x, y, n_boot=2000, n_breaks=2, min_levels=2, seed=0):
    """成对重采样：返回各转折点与各段斜率的重采样样本、成功率。

    失败（无合法网格组合 / OLS 奇异）的重采样不计入 CI 样本，计入失败率。
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    rng = np.random.default_rng(seed)
    brk_samples = [[] for _ in range(n_breaks)]
    slope_samples = [[] for _ in range(n_breaks + 1)]
    n_ok = 0
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        fit = fit_segmented(x[idx], y[idx], n_breaks=n_breaks,
                            min_levels=min_levels, refine=False)
        if not fit.ok:
            continue
        n_ok += 1
        for j in range(n_breaks):
            brk_samples[j].append(fit.breaks[j])
        for k, s in enumerate(fit.seg_slopes):
            slope_samples[k].append(s)
    arrs_b = [np.asarray(s) for s in brk_samples]
    arrs_s = [np.asarray(s) for s in slope_samples]
    return arrs_b, arrs_s, (n_ok / n_boot if n_boot else np.nan), n_ok


def _pct_ci(a):
    if len(a) == 0:
        return (np.nan, np.nan)
    return tuple(np.percentile(a, [2.5, 97.5]))


def plateau_verdict(x, y, n_breaks=2, min_levels=2, n_boot=2000, seed=0,
                    delta_bic_strong=6.0, ci_max_frac_span=0.6,
                    edge_margin_levels=1.0, min_boot_success=0.6,
                    plateau_slope_tol=None):
    """端到端：三段拟合 + 模型比较 + bootstrap CI + 判定。

    plateau_slope_tol：中间段"平"的斜率容差（评分尺度单位）。
    缺省用三段拟合残差标准差 * 1.0 作数据驱动容差。
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ux = np.unique(x)
    span = float(ux[-1] - ux[0])
    level_gap = np.min(np.diff(ux)) if len(ux) > 1 else span
    reasons = []

    lin = fit_flat_linear(x, y)
    fit = fit_segmented(x, y, n_breaks=n_breaks, min_levels=min_levels)

    if not fit.ok:
        return PlateauVerdict("inestimable", {}, {}, np.nan, 0,
                              np.nan, [f"fit_failed:{fit.fail_reason}"])

    delta_bic = lin.bic - fit.bic  # >0 支持三段
    if delta_bic < delta_bic_strong:
        reasons.append(f"delta_bic={delta_bic:.1f}<{delta_bic_strong}")
        return PlateauVerdict("monotonic", {}, {}, np.nan, 0, delta_bic, reasons)

    # 平台段斜率容差
    resid_sd = np.sqrt(fit.sse / fit.resid_df) if fit.resid_df > 0 else 0.0
    tol = resid_sd if plateau_slope_tol is None else plateau_slope_tol
    seg1, seg2, seg3 = fit.seg_slopes
    if not (seg1 > 0 and abs(seg2) <= tol and seg3 < 0):
        reasons.append(
            f"segment_pattern s1={seg1:.3g} s2={seg2:.3g} s3={seg3:.3g} (tol={tol:.3g})")
        return PlateauVerdict("monotonic", {}, {}, np.nan, 0, delta_bic, reasons)

    brk, slopes, success, n_ok = bootstrap_breaks(
        x, y, n_boot=n_boot, n_breaks=n_breaks, min_levels=min_levels, seed=seed)

    if success < min_boot_success:
        reasons.append(f"boot_success={success:.2f}<{min_boot_success}")
        return PlateauVerdict("inestimable", {}, {}, success, n_ok, delta_bic, reasons)

    ci = {}
    verdict = "plateau_estimated"
    names = ["t1", "t2"][:n_breaks]
    edge_margin = edge_margin_levels * level_gap
    for j, name in enumerate(names):
        lo, hi = _pct_ci(brk[j])
        if np.isnan(lo):
            verdict = f"plateau_{name}_inestimable"
            reasons.append(f"{name}: no_boot_samples")
            continue
        touch_edge = (lo <= ux[0] + edge_margin / 2 and hi >= ux[0]) or \
                     (hi >= ux[-1] - edge_margin / 2 and lo <= ux[-1])
        too_wide = (hi - lo) > ci_max_frac_span * span
        if touch_edge or too_wide:
            verdict = f"plateau_{name}_inestimable"
            reasons.append(
                f"{name}: edge_touch={touch_edge} too_wide={too_wide} "
                f"ci=({lo:.2f},{hi:.2f})")
        else:
            ci[name] = (float(lo), float(hi))

    slope_ci = {f"seg{k + 1}": _pct_ci(slopes[k]) for k in range(n_breaks + 1)}
    return PlateauVerdict(verdict, ci, slope_ci, success, n_ok, delta_bic, reasons)


# ========================================================================
# 肝基因集（axis2 stage 2 锁定交付物，只读复用）
# ========================================================================
FUNCTIONAL_MARKERS = ['Cyp1a2', 'Cyp2e1', 'Cyp2c29', 'Cyp2c37', 'Cyp2c39', 'Cyp2c44', 'Cyp2d9', 'Cyp2f2', 'Cyp3a11', 'Cyp3a16', 'Cyp3a25', 'Cyp3a41', 'Cyp3a44', 'Cyp7a1', 'Cyp8b1', 'Cyp27a1', 'Baat', 'Slc10a1', 'Cps1', 'Arg1', 'Ass1', 'Asl', 'Nags', 'Gls2', 'Alb', 'Ttr', 'Asgr1', 'Asgr2', 'Hal', 'Sds', 'Glul', 'Apoa1', 'Apoa2', 'Apoa4', 'Apob', 'Apoh', 'Pemt', 'Bhmt', 'Mat1a', 'Sardh', 'Agxt', 'Cyp2b9', 'Cyp2b10', 'Sesn2']
AGING_HIGH = ['Ar', 'Efemp1', 'Sult1a1', 'Rbm3', 'Enpp1', 'Gnai1', 'Gstt3', 'Serpine2', 'Serpinb1a', 'Ehbp1l1', 'Dpy19l3', 'Grm8', 'Gsta2', 'Cygb', 'Cryl1', 'Scn1b', 'Mgst3', 'Sytl1', 'Zfp54', 'Hsf2bp', 'Ppp3cc', 'Blnk', 'Ighm', 'Pde1a', 'Rpp40', 'Clec4n', 'Cd36', 'Tbc1d4', 'Ncam2', 'Mfsd4b4', 'Zfp951', 'Crygn', 'Tmem189', 'D630033O11Rik', 'Osbpl3', 'Zfp979', 'Grid1', 'Serpina3m', 'S1pr5', 'Ccdc3', 'Dkk3', 'Slc22a27', 'Atp11a', 'Cd79a', 'Impg2', 'Bhlhe41', 'Zfp992', 'D130043K22Rik', 'Npr2', 'Adam11', 'Ntrk1', 'Fads6', 'Srebf1', 'Cidec', 'Ildr2', 'Zap70', 'Pigr', 'Slc3a1', 'Ntrk2', 'Olfm3', 'Slc16a7', 'Nfkbiz', 'Cln6', 'Prps2', 'Gab2', 'Rasa4', 'Zfp820', 'Cenpb', 'Lsp1', 'Plekhb1', 'Kcp', 'Ccdc171', 'Ifi27', 'Gstt1', 'Sucnr1', 'Olfml1', 'Bgn', 'Bmp2k', 'Gpx3', 'Pla2g15', 'Lbh', 'Ppif', 'Dock7', 'Sri', 'Dmrta1', 'Rasa3', 'Cebpe', 'Emp2', 'Hnrnpd', 'Oxct1', 'Agl', 'Parp3', 'Bhlhe40', 'Man2a1', 'Osbpl7', 'Fasn', 'Ltbp1', 'Rarres2', 'Ssbp4', 'Cerk', 'Tbc1d10a', 'Pde4d', 'Galk2', 'Nat8', 'Mvp', 'Tnfrsf19', 'Inf2', 'Parp10', 'Enpp6', 'Serpina7', 'Tiam2', 'Sorl1', 'Cpsf4', 'Mme', 'Ttc36', 'Ank3', 'Ppp1r9a', 'Lyz2', 'Fign', 'Mapt', 'Cpeb1', 'Ddx59', 'Arsa', 'A2ml1', 'Epb41l1', 'Pltp', 'Tstd1', 'Capg', 'Ttc8', 'Fancl', 'Tifa', 'Dcn', 'Vat1', 'Efhd2', 'Gnat1', 'Dhrs7', 'Gstp2', 'Fmn1', 'Klhdc7a', 'Tnfrsf21', 'Nqo1', 'Wfdc2', 'Cd22', 'Smad6', 'Mmp12', 'Lgals3', 'Gstt2', 'Limd2', 'Serpina6', 'Pde4c', 'H2-Q6', 'Gadd45a', 'Mgat4b', 'Hcls1', 'Hnmt', 'Pfkp', 'Mpeg1', 'Zkscan7', 'Igha', 'Cplane1', 'Galnt15', 'Acvr2b', 'Notch2', '1810010H24Rik', 'Tmem176b', 'Unc13b', 'Rnd2', 'Cd19', 'Ripor2', 'Gas6', 'Atp6v0d2', 'Anks4b', 'Pag1', 'Pbx1', 'Noct', 'Psmb8', 'Dsg1c', 'Anxa1', 'Gsta4', 'Arhgap26', 'Snhg11', 'Tmem176a', 'Cd37', 'Tmem71', 'Lilr4b', 'Hamp', 'Cdc42ep1', 'Plscr2', 'H2-Q1', 'Cyp46a1', 'Eepd1', 'Sema4d', 'Myo9a', 'Prkab1', 'Zfp982', 'Echdc3', 'Rras', 'Map3k8', 'Tlr13', 'Arhgef6', 'Fitm1', 'Vim', 'Jchain', 'Dntt', 'Bdnf', 'Gpnmb', 'Asrgl1', 'Abcd2', 'Akap7', 'Papln', 'Abcc9', 'Prss8', 'Selenbp1', 'Coro1a', 'Tgfbr2', 'Pou2f2', 'Shisa5', 'Ldlr', 'Wipf1', 'Slc2a2', 'Mid1ip1', 'Stk10', 'Selplg', 'Rragc', 'Ctsb', '2310039H08Rik', 'Amy1', 'Mpc1', 'Phf20', 'Gal3st1', 'Fam47e', 'Plekhm2', 'Ighg1', 'Cyth4', 'Gata2', 'Trim30d', 'Uox', 'Kank2', 'Rabgap1l', 'Fam219b', 'Zfp444', 'Zeb2', 'Coro7', 'Nudt19', 'Pip4k2a', 'Slc38a3', 'Pcdh11x', 'Prex1', 'Gpr137b-ps', 'Ap5s1', 'Ggt5', 'Gabra3', 'Lgals1', 'Efcab2', 'Gas7', 'Rasgrp2', 'Thrsp', 'Igkc', 'Ntn1', 'Nlrc5', 'Renbp', 'Sh3bgrl3', 'Tmem53', 'Galns', 'Bdh2', 'Cx3cr1', 'Adssl1', 'Ankrd12', 'Fzd1', 'Lmo7', 'Kalrn', 'Cpsf4l', 'Adamdec1', 'Tlcd1', 'Tollip', 'Apobec3', 'Rab11fip1', 'Ppm1a', 'Sult1c2', 'Slc2a4', 'Jade1', 'Il2rg', 'Ift27', 'Tox', 'Zyx', 'Tpd52l1', 'Polm', 'Enpep', 'Dhcr24', 'Fam53b', 'Cd84', 'C3ar1', 'Sqor', 'Dennd1a', 'Clstn1', 'Tap2', 'Inpp5b', 'Il10ra', 'Tspyl4', 'Ednra']
AGING_LOW = ['Slc39a4', 'Selenbp2', '4833411C07Rik', 'Serpina3k', 'Ces4a', '4732465J04Rik', 'Cdh1', 'Igfbp1', 'Ugt2b38', 'Fkbp11', 'Hsd17b2', 'Serpina1e', 'Slc16a6', 'Peg3', 'Tspan33', 'C330002G04Rik', 'Nme1', 'Slco1a1', 'Hao1', 'Trp53inp2', 'Gstp1', 'Apom', 'Dio1', 'Cyp4a12b', 'Cyp4a12a', 'Cspg5', 'Ces3a', 'Hsd3b5', 'Ugt2b1', 'Keg1', 'Mup3', 'Mbl1', 'Chrna2', 'C8b', 'Mup2', 'F11', 'Dynll1', 'Car2', 'Cyp4v3', 'Prok1', 'Pitx3', 'Hacd1', 'C9', 'Crot', 'Elovl3', 'Tspan7', 'Chid1', 'Fam25c', 'Adh6-ps1', 'Acsl1', 'Appl1', 'Prdx4', 'Ncbp2', 'Pxmp4', 'Shld2', 'Comt', 'Adck5', 'Higd1a', 'Cyp2d40', 'Aadac', 'Tcf24', 'Mup7', 'Ndrg1', 'Cops7b', 'Acnat1', 'Aadat', 'Myl9', 'Ablim3', 'Tceal8', 'Car14', 'Pde9a', 'Ces3b', 'Pllp', 'Glt28d2', 'Gin1', 'Nfil3', 'Abcg2', 'Atp5g1', 'Mup14', 'Slc22a28', '9630013D21Rik', 'Ube2u', 'Lztfl1', 'Mug1', 'Eps8l2', 'Nhsl1', 'Creb3l3', 'Angptl4', 'Mup11', 'Ccng2', 'Osgin1', 'Nlrp12', 'Slc22a30', 'Pcp4l1', 'Cdkn2c', 'Hacl1', 'Nop10', 'Arntl', 'Slc17a3', 'Bri3bp', 'Serpinh1', 'Hax1', 'Memo1', 'Insig2', 'Wipi1', 'Rnf144b', 'Cyp4a32', 'Ppib', 'AI463229', 'Cyp4a31', 'Inhbc', 'Ypel2', 'Cmtm6', 'Slc45a3', 'Aox3', 'Cib1', 'Serpina9', 'Trir', 'Nop16', 'AI506816', 'Irf6', 'Cul2', 'Fabp1', 'Hamp2', 'Ahsg', 'Slc22a7', 'Ugt2b37', 'Mup15', 'Rarres1', 'Clpx', 'Cry1', 'Sparc', 'Hsp90aa1', 'Avpr1a', 'Abhd5', 'Crp', 'Acot8', 'Zfand6', 'Cldn1', 'Lifr', 'Sdf2l1', 'Desi2', 'Mfsd4b3', 'Oit3', 'Hsph1', 'Nid2', 'Rangap1', 'Mthfd2', 'Nudt7', 'Camkk2', 'Upf3b', 'Ethe1', 'Eln', 'Pdilt', 'Spp2', 'Ces2c', 'Mup18', 'Sgsm3', 'Nup62', 'Ccdc162', 'Fgd6', 'Chka', 'Flvcr1', 'Cyp39a1', 'Odf3b', 'Acox3', 'Them4', 'Cda', 'Eif4ebp3', 'B430010I23Rik', 'E2f8', 'Vhl', 'Zfp101', 'Tent5a', 'Chchd7', 'Hspe1', 'Inhba', 'Lama3', 'Clock', 'Rbpms', 'Flrt1', 'P3h1', 'Serpina1a', 'Cpeb2', 'Fut8', 'Mal2', 'D030056L22Rik', 'Lbhd1', 'Srd5a1', 'Cox6a1', 'Sec61g', 'Lad1', 'Snhg6', 'Slc16a1', '4932438A13Rik', 'Trim37', 'Tmem147', 'Slc25a33', 'Ahctf1', 'Meis1', 'Vmp1', 'Acot1', 'Asap2', 'Cyp2c40', 'Znrf2', 'Pfn2', 'Ccnf', 'Cyp2c68', 'Egfr', 'Cyp7b1', 'Nt5e', 'Josd2', 'Slc25a30', 'Ddc', 'Ndufc1', 'Mkks', 'Tsc22d3', 'G6pc', 'Spon2', 'Arl4a', 'Slc26a10', 'B3galt1', 'Igfals', 'Mthfr', 'Ndufaf2', 'Gpx1', 'Sco2', 'St5', 'Ptgr1', 'Qpct', 'Qsox1', 'Enho', 'D230025D16Rik', 'Cd276', 'Mtch2', 'Tmem160', 'Col3a1', 'Ahsa2', 'Lum', 'Sccpdh', 'Derl3', 'Alg3', 'Pnrc1', 'Myo1e', 'Rpusd3', 'Creld1', 'Ncoa5', 'Paqr9', 'Mup16', 'Wrnip1', 'Ndufa13', 'Dnmt3b', 'Alg8', 'Smagp', 'Lmbr1l', 'Serpina4-ps1', 'Scp2', 'Ctsf', 'Nectin2', 'Ndufa12', 'Rbm12b2', 'Pigf', 'Ston2', 'Jam2', 'Cyp4a10', 'Inmt', 'Serpina11', 'Ndufa4', 'Ndufb3', 'Ahsa1', 'Nucb2', 'Rab30', 'Sntg2', 'Reep5', 'Hist1h2bc', 'Amacr', '4930594M22Rik', 'Lgals4', 'Zfyve1', 'Epb41l4b', 'Nedd4l', 'Uqcrh', 'Ubxn1', 'Thap1', 'Olfr1033', 'B3gat3', 'Fgg', 'Csnk2b', 'Grb10', 'Timm13', 'Ndufb2', 'Cox7b', 'Kctd15', 'Ssr4', 'Tceal9', 'Creld2', 'Fxyd1', 'Fgf21', 'Atp5mpl', 'Ndufa1']
