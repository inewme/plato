# GSE212336 三角验证报告（2→3 月量纲跳变归因）

研究：小鼠成熟完成点（func 平台起点）转录组实测 · 任务①（三角验证）
日期：2026-12-13 · kernel：williamhlq/hahn-tri-v1（3 版：v1 画图 kwarg 崩、v2 DataFrame `.mean` 方法冲突崩、v3 通过；分析逻辑 v1 起未变，v1 已产出全部判定）· 数据：GSE212336（Hahn et al., Cell 2023，PubMed 37591239）

## 1. 判定（结论先行）

**在公共数据（GSE212336）+ 锁定判据（预登记带 [450,550]/[700,900]/(550,700)）下，2→3 月跳变归因不可判——三角无解，跨模态偏移主导**：

- Hahn bulk 皮层区 @3 月（突触面板，n=49，5 区）func 秩分 = **7105.6 ± 535.4**（男 7160.3 / 女 7053.1），落在全部预登记带之外（远高于 450–900）
- 与锚值并排：ENC4 sn 皮层 @2 月 = 469；TMS FACS 脑 @3 月 = 851；Hahn bulk @3 月 = 7106
- 按预登记分支：outside_all_bands → **跨模态偏移主导，三角无解，如实记录**（该分支比"落在 550–700 中间带"更强的证据形态：偏移量级 ~6300–6600 分，是跳变本身 +382 的 ~17 倍）
- 结构性原因（报告解释，不改判据）：秩分中心 (ndet+1)/2 在 bulk（检出 ~2 万基因，中心 ~1 万）与核/细胞级（检出 3–8 千基因，中心 ~1.5–4 千）不在同一量纲；同一突触面板在 bulk 组织中平均秩位置系统性高于单细胞——**跳变归因问题在此管线组合下没有可行三角解**
- 联合曲线重建建议（按预登记只提不跑）：重建必须模态配对——要么全单细胞源（弃 Hahn bulk），要么全 bulk 源（弃 ENC4/TMS）；或改用不依赖 (ndet+1)/2 中心的跨模态稳健评分（如秩分差分内标准化），后者超出本轮冻结判据，仅记录为建议

## 2. 元数据核实（先做项，全部属实记录）

| 核实项 | 结果 |
|---|---|
| 数据集 | GSE212336 = "A spatiotemporal map of the mouse brain reveals white matter tracts as vulnerable foci of aging"（Hahn et al. Cell 2023） |
| 样本量 | 847 样本 / 15 脑区 × 7 龄（3/12/15/18/21/26/28 月）/ 2 性别，C57BL/6JN ✓（counts 表 848 列 = 1 基因名列 + 847 样本列，GSM 元数据 `sample name:` 描述字段 847/847 完整映射，title 与 characteristics 交叉核验 847/847 一致） |
| counts | series-suppl 合并表 `GSE212336_BulkSeq_Counttable.txt.gz`（20.2MB，21076 基因 × 847 样本，symbol 风格，文库中位数 6.72M raw counts）直接下载 ✓ |
| 15 区名单 | Caudate putamen / Cerebellum / Choroid Plexus / Corpus callosum / Entorhinal cortex / Hippocampus (anterior) / Hippocampus (posterior) / Hypothalamus / Medulla / Motor cortex / Olfactory bulb / Pons / Subventricular zone / Thalamus / Visual Cortex |
| 皮层区子集 | **数据集无 Prelimbic/Prefrontal 类区**（15 区名单如上，如实记录）；按任务指定规则实际入选 5 区：Entorhinal cortex、Hippocampus (anterior)、Hippocampus (posterior)、Motor cortex、Visual Cortex → 281 样本（3 月 @5 区 n=49） |
| 性别 | 全龄段雄性均有；雌性止于 21 月（26/28 月雄性 only）→ 轨迹 26/28 点性别构成变化，已注明 |

## 3. 面板适用性（任务指定 FUNCTIONAL_MARKERS 检查，如实报告）

| 面板 | 基因覆盖 | 每样本检出 | 结论 |
|---|---|---|---|
| 突触 16 基因（Syn1/Snap25/Stx1a/Syt1/Dlg4/Homer1/Grin1/Grin2a/Gria1/Gria2/Camk2a/Bdnf/Slc17a7/Gad1/Gad2/Gabra1） | 16/16 | 15–16/16 | 主评分面板——**预登记口径声明**：联合曲线锚值 469/851 出自 brain-plateau-joint v1 的同一突触面板与同一秩分管线（norm_log + rank_score、同 (ndet+1)/2 中心化），三角对比必须同面板才可解释；任务文字中"脑区 func 面板用 FUNCTIONAL_MARKERS"若照办将与锚值不同构、对比无意义，故以突触面板为主、FUNCTIONAL_MARKERS 降为适用性检查（已在 kernel log 预登记段声明） |
| FUNCTIONAL_MARKERS 44（肝型） | 42/44 | 每样本 7–36（中位 20），min=7 仍过 ≥5 门槛 | **构成不适用于脑成熟**：肝功能基因在脑为低表达背景，@3 月皮层得分 −3833 ± 608（秩位置偏底部），是秩位置伪影而非脑功能度量——检出率不是失败模式（深度 bulk 大多 >0 可检出），构成效度才是。如实记录，不用于任何判定 |

## 4. 顺带交付：皮层区 func 全轨迹 3→28 月 + 1-break/ΔBIC

- 方向检验：spearman(age, syn) ρ = **+0.145**（p=0.015）——**与预登记预期（老年缓降或线性下降）方向相反的轻微上升**，如实记录
- 1-break：ΔBIC = −2.55（全体）/ −2.03（male only）→ **无断点支持**（轨迹保持单调/线性），无需 CI
- 逐龄均值（全体）：3 月 7106 → 12 月 7013（低谷）→ 18 月 7162 → 21 月 7211 → 26 月 7197 → 28 月 7302；无"平台起点"信号（轨迹不呈上升后平台形态）
- 与 TMS 18→24 月缓降互证：**不成立**——TMS FACS 18→24 月 −8.7%，Hahn bulk 皮层 18→28 月 **+2.0%**，方向相反。如实记录：秩分是相对量，bulk 组织老化时免疫/炎症基因上调会改变突触基因的相对秩位置，绝对表达下降可以表现为相对秩分不变甚至上升；单细胞（TMS）与 bulk（Hahn）的秩分轨迹方向不一致本身也是跨模态偏移的另一证据

## 5. 局限（全部如实列出）

1. **跨模态量纲**（核心局限）：ENC4/TMS 锚值为核/细胞级评分，Hahn 为组织 bulk 评分；中心化方式相同但 ndet 尺度相差 ~5–10 倍，绝对分值不可比——这正是三角无解的直接原因。评分管线（norm_log → rank_score、≥5 检出门槛、NaN 强制）与联合 kernel 完全同源，已按任务要求"同管线、跨模态谨慎、如实声明"执行。
2. **皮层子集不含前额叶类区**：GSE212336 的 15 区无 Prelimbic/Prefrontal；5 区皮层子集（含海马前后部）是任务指定规则下的最大可用集。
3. 雌性样本止于 21 月：26/28 月轨迹点为雄性 only，性别构成变化未校正（轨迹判定为"无断点"，对构成不敏感；敏感方向已由 male-only 复跑一致）。
4. FUNCTIONAL_MARKERS 面板在脑的结论仅适用于"适用性检查"，不外推。
5. 任务①预算：3/6 版本（2 次画图代码崩溃，分析逻辑零迭代）。

## 6. 三点并列（核心交付表）

| 源 | 模态 | 月龄 | 突触面板 func 秩分 | n |
|---|---|---|---|---|
| ENCODE4 cortex（Parse） | snRNA 核级 | 2 | 469 | 8658 核（联合 kernel v7） |
| **GSE212336 皮层 5 区** | **bulk 组织级** | **3** | **7105.6 ± 535.4** | **49** |
| TMS FACS 脑 | 单细胞 FACS | 3 | 851 | 319 细胞（联合 kernel v7） |

判定：**三角无解——跨模态偏移主导（Hahn 落点在全部预登记带之外）**；2→3 月 +81% 跳变的归因（TMS FACS 特异 vs 真实上升）在公共数据 + 锁定判据下维持**不可判**，完成点 ∈ (3,6] 月假设既未获支持也未被否证。

## 7. 措辞纪律声明

本报告使用"在公共数据+锁定判据下不可判/可判"句式；预期不符（轨迹方向相反、TMS 缓降不获互证）如实记录、不强行调和；未使用"证明/证实"式断言；三角无解结论与重建建议均为"在锁定判据下"的限定表述，未经独立验证。
