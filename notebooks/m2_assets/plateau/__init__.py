"""plateau：成熟平台双转折点估计（plato 仓库内实现，计划 §九修订版）。

模块构成：
- segmented：连续分段线性回归（hinge 表示）+ 转折点网格/细化搜索
- bayes_cp：转折点网格后验（敏感性分析，bcp/mcp 的纯 numpy 替代）
- inference：bootstrap 置信区间 + 平台存在性判定（"plateau / monotonic / inestimable"）

报告纪律（计划 §三）：转折点只报 CI 不报点估计；估不出标"无法估计"，不插值；
平台不存在（单调）本身是可发表结论。
"""

from .segmented import SegmentedFit, fit_segmented, seg_slopes, candidate_breaks
from .bayes_cp import bayes_cp_posterior, hpd_interval
from .inference import bootstrap_breaks, plateau_verdict, PlateauVerdict

__all__ = [
    "SegmentedFit", "fit_segmented", "seg_slopes", "candidate_breaks",
    "bayes_cp_posterior", "hpd_interval",
    "bootstrap_breaks", "plateau_verdict", "PlateauVerdict",
]
