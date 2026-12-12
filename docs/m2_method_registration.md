# M2 方法登记（转折点估计数值判据定稿，冻结版）

冻结日期：2026-12-12（M2 肝试点 kernel 运行前登记；早于任何真实数据结果查看与验证集回放）
依据：计划 §三/§五、m1_split_lock.md §3.5（判据先于回放书面化）、axis2 framework_spec.md（QC 门槛对齐）。
实现：plateau 模块（本仓库 plateau/*.py；单文件发布版 notebooks/m2_assets_kernel/plato_assets.py 生成链 gen_assets.py）。
本登记冻结后，M2–M5 全程与验证集一次性回放均按此执行；改动须另行书面记录理由并 commit。

---

## 1. 模型与估计

- 模型：连续分段线性（hinge 表示）`y = b0 + b1·x + Σ bj·max(x−tj,0)`；段斜率 = hinge 系数前缀和。
- 转折点候选网格 = 相邻观测年龄水平的中点；每段至少 `min_levels=2` 个年龄水平。
- 主估计 = 网格 OLS（穷举所有合法断点组合）+ Nelder-Mead 连续细化（细化解违反段水平约束则回退网格解）。
- 敏感性 = 断点网格后验 HPD（均匀断点先验、Jeffreys σ²、系数解析积分，后验 ∝ SSE^−(n−p)/2；bcp/mcp 的纯 numpy 替代）。
- 模型比较：三段 vs 线性基线，ΔBIC = BIC_linear − BIC_3seg。

## 2. 不确定度与"无法估计"数值判据（冻结）

| 判据 | 冻结值 | 含义 |
|---|---|---|
| delta_bic_strong | 6 | ΔBIC < 6 → 判 `monotonic`（三段结构不支持；可发表结论分支） |
| plateau 斜率模式 | s1>0, \|s2\|≤tol, s3<0（tol = 三段拟合残差 SD） | 任一不满足 → `monotonic` |
| bootstrap | 成对重采样 n=4000，seed=20261211；成功率 ≥ 0.6 | 成功率 <0.6 → `inestimable` |
| CI 过宽 | 转折点 95% CI 宽 > 0.6 × 年龄跨度 | 该侧转折点 → "无法估计" |
| 贴端点 | CI 触及数据端点 ± 1.0 × 最小年龄间隔/2 | 该侧转折点 → "无法估计"（对应断奶-性成熟空档情形） |
| CI 类型 | bootstrap 百分位 [2.5, 97.5] | 点估计不对外报告（计划 §三） |
| 两法一致 | bootstrap CI 与 HPD 区间重叠 | 重叠 → 报"稳健"；不重叠 → 如实报告，以 bootstrap 为主判 |

"无法估计"标注**逐转折点独立判定**：一侧不可估不影响另一侧报告（`plateau_t1_inestimable` 等词表）。

## 3. QC 门槛（Go/No-Go，M2 肝试点）

1. **方向 sanity**：功能标志评分随年龄 Spearman ρ<0（CYP450/肝功能下降）；衰老轴评分 ρ>0。任一方向错误 → No-Go（评分实现有错或轴方向定义失效）。
2. **噪声门槛**（framework_spec QC-1 类比）：LOO 噪声 δ_noise = 逐年龄（雄 n=4）留一均值 SD 的**跨年龄最大值**；δ_bio = 0.10 × |最末年龄均分 − 最初年龄均分|（10% 跨度约定）。Go 要求雄性主推断（func 标志）δ_noise < δ_bio。
3. **转折点可判性**：至少衰老起点（t2）一侧 CI 达 §2 可报告标准（t1 允许因 1m 前无数据点而"无法估计"——bulk 最早 1 月龄，成熟完成点左侧锚点先天不足，此为 M1 已预判的预期内结局）。

Go/No-Go 综合：1+2 通过 → 双转折点管线进入 M3 全组织图谱；1 通过 2 不过 → 收窄为单转折点（衰老起点）图谱，论文主张降级；1 不过 → 停线排查评分实现。

## 4. 数据与实现约定（M2 kernel）

- 数据：GSE132040 肝 bulk（雄 10 年龄点 × n=4 主推断；雌 8 点 × n=2 稳健性检查）；CP10K+log1p；singscore 型列内秩评分（dualaxis.scoring 逐位移植，检测数 <5 计 0 口径）。
- 基因集：axis2 stage 2 锁定肝 functional_markers（44 基因）、aging_high/aging_low（各 300；只读复用）。
- 幂等与复现：seed 固定；GEO 原始文件 sha256 记入 M2 报告；kernel 版本与 plato_assets 版本对应关系记入报告。
- 组成效应：bulk 层无细胞组成问题（whole-organ）；单细胞层（droplet/FACS 池化）组成建模按计划 §五.3 在 M3 实现，M2 不涉及。

## 5. 验证集回放接口（预登记，回放时不得修改）

- GSE132901（Calico）：按动物合并技术重复 → 伪批量评分（同 §4 实现与参数）→ 衰老轴方向检验（split_lock P1）。change-point 不估（2 年龄点，结构上不可判——split_lock P2）。
- Tabula Sapiens v2：仅描述性回放（split_lock §2.2），按本文档 §2 词表记录 `inestimable` 预期内结局。
- 回放用 plateau 模块以 plato_assets utility kernel 的 git-标记版本为准；不迭代参数、不回调。
