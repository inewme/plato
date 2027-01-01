# v2 Regeneron 独立复核（T1）— 预注册与判据冻结文档

登记日期：2026-12-19（**早于本扩展任何推断结果查看**；此前仅完成数据存在性、样本设计、基因覆盖核实，未计算任何组织级轨迹或 ΔBIC）
性质：**post-submission extension**（v1.5.20 投稿包已冻结，本扩展不改 v1 任何判据、数值、裁决、文件）
运行前冻结：本文件先落盘，再提交 Kaggle kernel `williamhlq/plato-v2-regeneron-replication` 运行；跑完不回改判据。

---

## 1. 范围（冻结）

- **只复核衰老段结构**：数据最早时间点为 6 月，**不覆盖 0–2 月成熟段**；不估计成熟完成点、不涉及文献锚、不改 v1 的定位与保守带。
- 复核对象：v1 §3 结构审计（近线性主导；肝单转折减速为探索级）在独立高 N 队列中的可重复性。
- 数据：
  - **GSE314817（小鼠）**：24 组织 × 6 龄（6/12/18/21/24/27 月）× 两性；每组织×龄×性别 n=4–10（中位 8）；计数矩阵 25,113 基因 × 2,432 样本，样本 ID 与 GEO 元数据 2432/2432 匹配。
  - **GSE314970（大鼠）**：28 组织 × 7 龄（6/9/12/18/21/24/27 月）× 雄性；每组织×龄 n=2–13（中位 12）；计数矩阵 30,454 基因 × 2,160 样本，2160/2160 匹配。
  - 注：计数矩阵文件名 `wo_muscle`，不含 4 块肌肉（diaphragm/soleus/gastrocnemius/tibialis anterior，另行提交）；本扩展不涉及肌肉翼 CI 复核。
- 样本纳入：全部样本，不做任何离群剔除、不做二次过滤。

## 2. 评分（与 v1 冻结 kernel 完全一致）

- `plato_assets.norm_log`（CP10K → log1p）→ `plato_assets.rank_score`（singscore 型列内秩评分，检测数 <5 计 0）。
- 基因集：axis2 锁定 `AGING_HIGH` / `AGING_LOW` 各 300 基因（只读复用，不改集合）。
- 符号匹配：大小写折叠后与计数矩阵 GeneName 求交集，映射回矩阵实际符号；覆盖数如实报告（小鼠：286/300 + 285/300；大鼠：271/300 + 243/300）。
- 评分在物种全矩阵上一次性完成（列内秩评分，样本间独立）。

## 3. 分析单元与角色（冻结）

- 小鼠：**组织 × 性别**（24×2 = 48 个单元）；`male` = 主复核层（对应 v1 雄性主推断），`female` = 次要层 + 性别一致性检验。
- 大鼠：**组织 × 雄性**（28 个单元）；`male` = 跨物种复核层。
- 每个单元：x = 年龄（月，数值 6/12/18/21/24/27 或 6/9/12/18/21/24/27），y = 每样本 aging_score（全部样本进入拟合，不按年龄聚合）。

## 4. 结构判定（沿用 m2/m3 冻结判据，不重登记）

- 线性基线：`fit_flat_linear`；单转折：`fit_segmented(n_breaks=1, min_levels=2)`；`ΔBIC1 = BIC(linear) − BIC(structured)`（正值为支持结构），**ΔBIC1 ≥ 6 → single_turn=1（单转折候选）**。
- 斜率比（第二指标，冻结定义）：`slope_ratio = s2 / s1`；`|r|>1` = acceleration，`0<r<1` = deceleration，`r<0` = direction_flip。
- 转折点 CI：bootstrap 成对重采样 n=4000、min_levels=2、成功率 ≥ 0.6；CI 宽 > 0.6 × 年龄跨度或贴端点 → 该侧 **inestimable**（`t_reportable=0`）；CI-only 报告纪律；HPD 用 `bayes_cp_posterior(n_breaks=1)` + `hpd_interval(0.95)` 作一致性参考。
- seed：`20261211 + 单元序号`（每单元确定、互不重复）。
- 双转折：记录 `ΔBIC2 = BIC(linear) − BIC(2brk)` 与**合法网格组合数**；小鼠 6 龄只有 1 组合法断点对（15, 22.5 月），大鼠 7 龄亦极少 → 预注册声明：**双转折在本设计下不作解释性主张**（`dual_note = constrained`），不改变任何判定。
- 方向合理性：每单元 Spearman ρ（x vs y），预期 > 0（aging 轴随龄上升），只作 sanity check，不作判定。

## 5. 预注册终点与判定规则（跑完不许挑）

| 编号 | 终点 | 判定规则 |
|---|---|---|
| **E1** | 近线性主导（主层：小鼠 male） | 报告 24 个组织中 `single_turn=1` 的组织数与名单；同时报告小鼠 female、大鼠 male 的同口径计数。**无论多少都如实报告**；若与 v1（TMS 1/17）同向为“近线性主导”，记为独立复核一致。 |
| **E2** | 肝减速独立复核 | 分别报告 3 个单元：小鼠 male 肝、小鼠 female 肝、大鼠 male 肝 的 `ΔBIC1`、`single_turn`、`slope_ratio`、`ratio_class`、`t_reportable`、`t_ci`。**规则**：若小鼠 male 肝（主单元）满足 `single_turn=1` 且 `ratio_class=deceleration` → 记为“肝减速获得独立复核”；若 female/rat 同向则记为一致性支持；若主单元不满足 → 如实记“未在 Regeneron 复核”（有界阴性），**不得**用其它单元替换主单元结论。 |
| **E3** | 性别一致性（小鼠） | 逐组织比较 male vs female：`single_turn` 一致率；线性斜率符号一致率；两性 `ΔBIC1` / `slope_ratio` 的跨组织 Spearman ρ（描述性）。 |
| **E4** | 物种一致性（小鼠 male vs 大鼠 male） | 20 个同名组织：`single_turn` 一致率；线性斜率符号一致率；跨组织 Spearman ρ（描述性）。 |
| **E5** | 双转折 | 仅记录 `ΔBIC2` 与合法网格数，标注 `constrained`，不作主张。 |

## 6. 交付物

- `v2_regeneron/results/`：`v2_regeneron_verdicts.csv`（每单元一行）、`v2_regeneron_age_summary.csv`（每组织×性别×龄 n/mean/sem）、`v2_regeneron_summary.json`（E1–E5 汇总）。
- `v2_regeneron/report.md`：结果 + “能否加入论文”的评估（不改稿件）。
- kernel：`v2_regeneron/kernel/`（Kaggle：`williamhlq/plato-v2-regeneron-replication`；挂载 `plato-plateau-assets` 与 `plato-v2-regeneron-fetch` 输出）。

## 7. 纪律

- 不回改 v1 冻结件（`docs/eLife/`、`docs/paper_draft*.md`、`docs/m3_*`、`docs/m4_*` 等）。
- 若将来并入论文，只作为 post-submission extension 段落，经 eLife 返修/审稿意见路径，由用户决定。
- 任何偏离（如数据缺列、fit 失败）如实记录为 `flags`，不静默修补。
