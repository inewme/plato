# v2 Regeneron 独立复核（T1）— 报告

日期：2026-12-19
性质：**post-submission extension**（不改 v1 任何判据、数值、裁决、文件）
预注册：`v2_regeneron/preregistration.md`（跑前冻结）
Kernel：`williamhlq/plato-v2-regeneron-replication`（COMPLETE；挂载 `plato-plateau-assets` + `plato-v2-regeneron-fetch` 输出）
结果：`v2_regeneron/results/`（`v2_regeneron_verdicts.csv`、`v2_regeneron_age_summary.csv`、`v2_regeneron_summary.json`、kernel log）

---

## 1. 做了什么

- 数据：GSE314817（小鼠 bulk，24 组织 × 6 龄 6/12/18/21/24/27 月 × 两性，2,432 样本）与 GSE314970（大鼠 bulk，28 组织 × 7 龄 6/9/12/18/21/24/27 月 × 雄性，2,160 样本）；全部样本纳入，无剔除。
- 评分：与 v1 完全一致的 `plato_assets`（CP10K→log1p→singscore 型列内秩评分，检测数<5 计 0）；基因集 `AGING_HIGH`/`AGING_LOW` 各 300（大小写折叠匹配：小鼠 286/300 + 285/300，大鼠 271/300 + 243/300）；全部 4,592 个样本均得分（NaN=0）。
- 分析单元：小鼠 24 组织 × 2 性别 = 48 单元（male = 主复核层）；大鼠 28 单元（male）。共 76 个单元。
- 判据：沿用 m2/m3 冻结判据 —— `ΔBIC1 = BIC(linear) − BIC(1-brk)`，≥6 为单转折候选；bootstrap n=4000、成功率≥0.6；CI 宽>0.6×span 或贴端点 → inestimable；CI-only 纪律；`slope_ratio = s2/s1`。
- 双转折：小鼠 6 龄仅 1 组合法网格断点对（15, 22.5 月），大鼠 7 龄 3 组 → 按预注册**只记录、不解释**（`dual_note=constrained`）。

## 2. 结果（E1–E5）

### E1 近线性主导（主终点）

| 层 | 单元数 | 近线性（ΔBIC1<6） | 单转折候选（ΔBIC1≥6） | 候选组织 |
|---|---|---|---|---|
| 小鼠 male（主复核层） | 24 | 21（87.5%） | **3（12.5%）** | hippocampus (8.6)、skin (7.6)、thymus (6.1) |
| 小鼠 female | 24 | 22（91.7%） | **2（8.3%）** | liver (7.6)、thyroid gland (7.3) |
| 大鼠 male | 28 | 23（82.1%） | **5（17.9%）** | bone marrow (6.2)、cornea (11.7)、duodenum (7.6)、retina (9.3)、thymus (9.3) |
| 合计 | 76 | **66（86.8%）** | 10（13.2%） | — |

- 10 个单转折候选中：8 个 `direction_flip`（斜率翻转）、1 个 `acceleration`（小鼠 male thymus，ratio 5.25）、1 个 `deceleration`（小鼠 female liver，ratio 0.052）。
- 方向 sanity：ρ>0 的单元 70/76（小鼠 M 21/24、F 23/24；大鼠 M 26/28），中位 ρ 0.31–0.45；线性斜率为负的仅 4 个单元（小鼠 M jejunum −0.05、spleen −4.98；大鼠 M spleen −1.51、cornea −3.59）。
- **解读**：独立高 N 两物种两性数据与 v1 TMS（16/17 近线性，1/17 单转折）同向 —— 近线性主导成立；单转折命中率 13.2% vs v1 5.9%，同量级、略高，且几乎都是方向翻转型而非“平台型”。

### E2 肝减速独立复核（主终点）

| 单元 | n | ΔBIC1 | single_turn | slope_ratio | class | t CI (reportable) | Spearman ρ |
|---|---|---|---|---|---|---|---|
| **小鼠 male 肝（主单元）** | 51 | **−3.5** | 0 | — | — | — | 0.798 |
| 小鼠 female 肝（次要） | 50 | 7.6 | 1 | 0.052 | deceleration | [15.0, 22.5] 月（可报） | 0.470 |
| 大鼠 male 肝（次要） | 77 | 0.6 | 0 | — | — | — | 0.551 |

- **主单元未复现**：小鼠雄性肝近线性（ΔBIC1=−3.5）；大鼠肝亦近线性（0.6）。
- 仅小鼠雌性肝出现单转折减速（ΔBIC1=7.6，ratio 0.052，CI [15.0, 22.5] 月；bootstrap 成功率 1.0，HPD [15.0, 22.5]）——次要观察，不能替代主单元结论。
- **判定（按预注册）**：肝减速**未在 Regeneron 主单元获得独立复核**（有界阴性）。v1 将其定为“探索级”是恰当的，不应升级。

### E3 性别一致性（小鼠，24 组织）

- 单转折判定一致率 **19/24 = 0.792**（不一致的 5 个组织即 male 3 个 + female 2 个，无重叠）。
- 线性斜率符号一致率 **22/24 = 0.917**。
- 跨组织 ΔBIC1 的 Spearman ρ = **−0.331**（无正相关：male 证据强的组织 female 并不强）。
- 两性都有单转折的单元数为 0（`slope_ratio` 可比的单元数 0）。

### E4 物种一致性（小鼠 male vs 大鼠 male，20 个同名组织）

- 单转折判定一致率 **17/20 = 0.85**（仅 thymus 两物种均命中；不一致：mouse hippocampus vs rat bone marrow、duodenum）。
- 线性斜率符号一致率 **19/20 = 0.95**（唯一不一致：jejunum，mouse −0.05 vs rat +1.77）。
- 跨组织 ΔBIC1 的 Spearman ρ = **0.253**。

### E5 双转折

- `ΔBIC2` 已记录（`v2_regeneron_verdicts.csv`），但小鼠仅 1 组合法断点对、大鼠 3 组 → `constrained`，不作解释性主张。若干单转折候选的 ΔBIC2 > ΔBIC1（如 rat thymus ΔBIC2=16.7 vs ΔBIC1=9.3；rat retina 23.0 vs 9.3），提示双转折拟合更优但受网格约束，不纳入结论。

## 3. 限制与注意事项（写入任何文字时必须带上）

1. **无 0–2 月段**（最早 6 月）：不能触碰成熟完成点定位、文献锚、保守带；只复核衰老段结构。
2. **年龄点少**（小鼠 6、大鼠 7）：单转折合法候选网格很小（小鼠 3 个：15 / 19.5 / 22.5 月；大鼠 4 个：10.5 / 15 / 19.5 / 22.5 月）→ CI 粗；双转折不可解释（小鼠 1 组、大鼠 3 组）。
3. **一个退化 CI**：大鼠 thymus 的 t CI = [22.5, 22.5]（bootstrap 全部落在同一网格点），虽按冻结规则可报，但应视为退化、不作强主张。
4. **小鼠品系**：Regeneron 小鼠为 C57BL/6J，与 TMS 同品系 → 不是品系独立的复核；大鼠为 SD 雄性。
5. **组织面板不同**：小鼠矩阵 `wo_muscle` 不含 4 块肌肉，亦无肺/全脑/胰腺；TMS 17 器官与 Regeneron 24/28 组织仅部分同名（同名 20 个）。
6. **多重比较**：76 个单元各做一次 ΔBIC 检验，13.2% 命中率未做多重校正（v1 的 1/17 也是同口径）；10 个命中里 8 个是方向翻转，是否为真结构仍需独立验证。
7. 评分实现与 v1 相同，但数据来自不同建库/定量流程（Regeneron 自报 raw counts）。

## 4. 能不能加到论文里？

**可以加，但只作为 post-submission extension 的独立复核注记，不改 v1 任何数字与结论；是否加由你决定。**

建议可加的内容（2–3 句 + 可选的 1 个小表，放 eLife 返修/审稿回复或 v2 文档；现在不动已投稿稿件）：

- 支持性：独立两物种两性高 N 队列（Regeneron，76 个组织×性别单元）中 66/76（86.8%）单转折 ΔBIC1<6、方向 sanity 70/76 为正，与 v1 结构审计“近线性主导”同向 → 可写为结构审计的**独立复核一致**。
- 阴性/边界：同一数据中**未复现**肝单转折减速（小鼠雄性 ΔBIC1=−3.5；大鼠 0.6；仅小鼠雌性肝出现减速，探索级）→ 可写为“v1 把肝减速定为探索级是稳健的”，不宜升级；同时说明性别一致（斜率符号 92%）与物种一致（95%）但断点判定一致率仅 79%/85%。
- 限制照 §3 写全（无 0–2 月段、6–7 龄、双转折 constrained、CI 粗、一个退化 CI）。

**不建议加**：任何把 Regeneron 结果写成“验证了定位/成熟完成点”的表述（数据不覆盖 0–2 月）；任何用 female liver 替代主单元宣称“肝减速复现”的写法。

## 5. 文件清单

- `v2_regeneron/preregistration.md` — 预注册（跑前冻结）
- `v2_regeneron/kernel/v2_regeneron_replication.py` + `kernel-metadata.json` — 分析 kernel
- `v2_regeneron/results/v2_regeneron_verdicts.csv` — 76 单元逐行判定
- `v2_regeneron/results/v2_regeneron_age_summary.csv` — 各单元逐龄 n/mean/sem
- `v2_regeneron/results/v2_regeneron_summary.json` — E1–E5 汇总
- `v2_regeneron/results/plato-v2-regeneron-replication.log` — kernel 日志
- 数据下载 kernel：`notebooks/v2_regeneron_fetch/`（Kaggle `williamhlq/plato-v2-regeneron-fetch`）
