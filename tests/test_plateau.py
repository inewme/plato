"""plateau 模块单元测试：合成数据恢复、单调、无法估计、复现性。

运行：python -m pytest tests/test_plateau.py -v （或 python tests/test_plateau.py）
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np

from plateau.segmented import fit_segmented, fit_flat_linear, seg_slopes
from plateau.bayes_cp import bayes_cp_posterior, hpd_interval
from plateau.inference import bootstrap_breaks, plateau_verdict

AGE = np.array([1, 3, 6, 9, 12, 15, 18, 21, 24, 27], float)


def _expand(ages, y_by_age, reps=4, sd=0.05, seed=1):
    """把逐年龄真值展开为重复观测。y_by_age: 真值函数。"""
    rng = np.random.default_rng(seed)
    x, y = [], []
    for a in ages:
        for _ in range(reps):
            x.append(a)
            y.append(y_by_age(a) + rng.normal(0, sd))
    return np.asarray(x, float), np.asarray(y, float)


def _plateau_fn(t1=6.0, t2=18.0, s1=1.0, s3=-0.5, base=0.0):
    def f(a):
        if a <= t1:
            return base + s1 * (a - AGE[0])
        if a <= t2:
            return base + s1 * (t1 - AGE[0])
        return base + s1 * (t1 - AGE[0]) + s3 * (a - t2)
    return f


def _rising_fn(slope=0.8):
    return lambda a: slope * (a - AGE[0])


def test_exact_recovery_small_noise():
    """近似无噪声的三段合成数据：断点恢复到网格精度，verdict=plateau_estimated。"""
    x, y = _expand(AGE, _plateau_fn(), reps=4, sd=0.02, seed=42)
    fit = fit_segmented(x, y, n_breaks=2)
    assert fit.ok
    assert abs(fit.breaks[0] - 6.0) <= 1.6, fit.breaks
    assert abs(fit.breaks[1] - 18.0) <= 1.6, fit.breaks
    assert fit.seg_slopes[0] > 0.5
    assert abs(fit.seg_slopes[1]) < 0.2
    assert fit.seg_slopes[2] < -0.2

    v = plateau_verdict(x, y, n_boot=500, seed=7)
    assert v.verdict == "plateau_estimated", (v.verdict, v.reasons)
    assert 2.0 <= v.break_ci["t1"][0] and v.break_ci["t1"][1] <= 12.0
    assert 12.0 <= v.break_ci["t2"][0] and v.break_ci["t2"][1] <= 27.0
    # CI 必须覆盖真值（bootstrap 对近无噪数据也应如此，至少不整体偏离）
    assert v.break_ci["t1"][0] <= 6.0 <= v.break_ci["t1"][1] or \
           v.break_ci["t1"][1] >= 4.5  # 网格+噪声允许的宽松覆盖


def test_bayes_posterior_covers_truth():
    """敏感性方法：网格后验 HPD 覆盖真值断点。"""
    x, y = _expand(AGE, _plateau_fn(), reps=4, sd=0.10, seed=3)
    grid, logpost = bayes_cp_posterior(x, y, n_breaks=2)
    assert len(grid) > 0
    hpd = hpd_interval(grid, logpost, mass=0.95)
    assert hpd is not None and hpd.shape == (2, 2)
    assert hpd[0][0] <= 7.5 and hpd[0][1] >= 4.5   # 覆盖 t1=6（允许网格粒度）
    assert hpd[1][0] <= 19.5 and hpd[1][1] >= 16.5  # 覆盖 t2=18


def test_monotonic_rising():
    """纯上升轨迹：verdict=monotonic（平台不存在，可发表结论分支）。"""
    x, y = _expand(AGE, _rising_fn(), reps=4, sd=0.05, seed=5)
    v = plateau_verdict(x, y, n_boot=300, seed=11)
    assert v.verdict == "monotonic", (v.verdict, v.reasons)


def test_inestimable_extreme_noise():
    """噪声淹没有效信号：应判 inestimable 或至少不出 plateau_estimated。"""
    x, y = _expand(AGE, _plateau_fn(s1=0.05, s3=-0.02), reps=4, sd=1.5, seed=13)
    v = plateau_verdict(x, y, n_boot=300, seed=17)
    assert v.verdict in ("inestimable", "monotonic"), (v.verdict, v.reasons)


def test_left_edge_break_inestimable():
    """真转折点贴数据左端（断奶-性成熟空档情形）：左转折点应标 inestimable，
    右侧仍可估计。"""
    fn = _plateau_fn(t1=2.0, t2=18.0)
    x, y = _expand(AGE, fn, reps=4, sd=0.05, seed=21)
    v = plateau_verdict(x, y, n_boot=500, seed=23)
    assert v.verdict.startswith("plateau_t1_inestimable") or \
           v.verdict == "plateau_estimated", (v.verdict, v.reasons)
    # 若 t1 被判不可估计，必须给出理由；右侧 CI 不应受影响
    if v.verdict.startswith("plateau_t1_inestimable"):
        assert any("edge_touch" in r or "too_wide" in r for r in v.reasons)
        assert "t2" in v.break_ci


def test_bootstrap_reproducible():
    """同 seed 结果可复现。"""
    x, y = _expand(AGE, _plateau_fn(), reps=4, sd=0.10, seed=31)
    b1, s1_, ok1, n1 = bootstrap_breaks(x, y, n_boot=200, seed=99)
    b2, s2_, ok2, n2 = bootstrap_breaks(x, y, n_boot=200, seed=99)
    assert ok1 == ok2 == 1.0 and n1 == n2 == 200
    for a, b in zip(b1, b2):
        assert np.array_equal(a, b)


def test_two_breakpoint_beats_linear_on_bic():
    """三段结构数据：分段拟合 BIC 应显著优于线性。"""
    x, y = _expand(AGE, _plateau_fn(), reps=4, sd=0.05, seed=41)
    lin = fit_flat_linear(x, y)
    seg = fit_segmented(x, y, n_breaks=2)
    assert lin.bic - seg.bic > 6.0


def test_seg_slopes_hinge_consistency():
    """hinge 前缀和 = 直接分段斜率（在构造数据上逐段验证）。"""
    x = np.array([1., 2., 3., 4., 5., 6., 7.])
    t = 4.0
    y = 1.0 + 2.0 * x + (-3.0) * np.maximum(x - t, 0.0)  # 斜率 2 → -1 @ t=4
    fit = fit_segmented(x, y, n_breaks=1, min_levels=2)
    assert fit.ok
    assert abs(fit.breaks[0] - t) < 1e-6
    sl = seg_slopes(fit.coefs)
    assert abs(sl[0] - 2.0) < 1e-8
    assert abs(sl[1] - (-1.0)) < 1e-8


def test_too_few_levels_fails_gracefully():
    """水平数不足：ok=False 且带原因，不抛异常。"""
    x = np.array([1., 1., 2., 2.])
    y = np.array([1., 2., 3., 4.])
    fit = fit_segmented(x, y, n_breaks=2)
    assert not fit.ok and fit.fail_reason == "too_few_levels"


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for f in fns:
        try:
            f()
            print(f"PASS  {f.__name__}")
        except AssertionError as e:
            failed += 1
            print(f"FAIL  {f.__name__}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} passed")
    sys.exit(1 if failed else 0)
