"""bootstrap 置信区间与平台存在性判定。

判定输出（预注册词汇，M2 方法登记定稿）：
- "plateau_estimated"    三段结构成立，两转折点 CI 可报
- "plateau_left_inestimable" / "plateau_right_inestimable"
                         平台结构成立但相应侧转折点贴数据端点 / CI 过宽 / 重采样失败过多
- "monotonic"            三段相对线性无改进（ΔBIC 不达门槛）——平台不存在，可发表结论
- "inestimable"          数据/噪声不足以支撑任何转折点估计

数值判据均为参数，M2 报告定稿后冻结：
- delta_bic_strong = 6     三段相对线性模型的强支持门槛
- ci_max_frac_span = 0.6   转折点 CI 宽度超过年龄跨度 60% → 该侧"无法估计"
- edge_margin_levels = 1.0 CI 触及端点不足 1 个年龄水平间隔 → 该侧"无法估计"
- min_boot_success = 0.6   bootstrap 成功率下限
"""

from dataclasses import dataclass

import numpy as np

from .segmented import fit_segmented, fit_flat_linear, SegmentedFit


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
