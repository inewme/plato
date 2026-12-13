# 对审稿意见的逐条回应（v1.5.1 修复说明）

**稿件**：A first-generation localization of the maturation-completion point: mouse ≈ 2 months, human 18–20 years, and the post-pubertal maturation tail — with a preregistered audit of why public data reach only literature-anchored precision（commit ad5c370，2026-12-13）

**总体立场**：选择审稿人给出的**路径 B**（维持"第一代定位"正向先行框架 + 大修补齐），不采纳路径 A（主张收敛为纯审计）。理由：审稿人的主张–证据对照表第 7 行已确认"bulk 信号被组成效应掩蔽"为可信实证增量、第 2 行确认人侧引文准确，第 1 行确认收敛方向一致——定位主张与审计论证在稿件内本来就是一体的（§1.2 明言"审计不是本文结论，而是精度边界论证"），路径 A 会把一个已被审稿人认可的结构拆掉。路径 B 要求的全部补齐项（功效分析、门限统计披露、图形、编码、引文）本轮已执行完毕，逐条见下。

感谢审稿人对预注册纪律、一次性回放、勘误登记的肯定。审稿意见中的多数阻断级问题属实且已修复；同时有几处审稿人自己的核验有误（§四.1 "≤2 月"、M1 "ΔBIC −2.9"、M2 "PsychAD 0–17 岁"、M4 的数值推断、M8 "PanSci 已被用于联合曲线"），出于同一审计纪律，逐条说明如下——所有反驳均附仓库工件路径，可复核。

---

## 一、阻断级问题

### 1. 全文 Unicode 乱码 — **属实，已修复（双根因）**

根因一：重建脚本的 `Get-Content -Raw` 缺 `-Encoding UTF8`，PowerShell 5 按 GBK 读 UTF-8 源导致二次编码损坏。根因二：脚本文件本身无 BOM，PS5 将脚本内非 ASCII 字面量按 ANSI 解析。两处均已修复，manuscript.md + docx 全文重建并程序化校验（残留乱码字符 = 0）。审稿人推断"≈ 被吞成 ≤"正确解释了标题问题：**原稿标题自始为 "≈ 2 months"，乱码使其呈现为 "≤2"**——审稿意见四.1 与 M2 中所有 "≤" 的表述均由此而来，原文无此主张。

### 2. 合规与完整性占位 — **属实，待用户补全**

作者贡献/ORCID/基金/利益冲突为用户决定项（稿件明示占位纪律），投稿前由人类作者补全；"the agent does not submit" 内部表述将随占位符一并删除。eLife 的 AI 辅助披露：本稿分析与初稿由 agent 管线生成、由人类作者裁决与审定，将在投稿系统披露栏如实申报。

### 3. Figure 1/3 拟合线脱节 + 空面板 — **属实，已修复；但根因与审稿人推断不同**

根因是**绘图脚本把 `np.polyfit` 返回的 [斜率, 截距] 顺序用反**（画成了"斜率 + 截距×x"），纯绘图 bug——**拟合线不在另一套未中心化分数上计算**，全部统计量（ΔBIC、CI、判定）来自 verdicts 工件、从未受影响。已修正重绘：红线贴合数据、fig3 空面板已删、**17/13 个面板标题现在逐格标注 ΔBIC(1-brk) 值**（fig1 标注取自 results/m3_atlas_batch/atlas_structure_verdicts.csv，fig3 取自 results/m4_gtex/m4_gtex_verdicts.csv），"16/17 近线性""13/13 近线性"的数字证据现在直接可见于图上。注意 fig1 中 heart 面板标注 ΔBIC = −2.9——审稿意见 M1 的"肌 CI ΔBIC −2.9"疑由此格误读（心与腓肠肌是相邻面板；肌的真实值见 M1 回应）。

---

## 二、主要科学问题（M1–M12）

### M1. 肌 CI 与门限 — **审稿人数字有误；披露已补齐**

1. **"ΔBIC −2.9"不存在于任何工件**。腓肠肌的真实值是 **ΔBIC −12.9**（results/m6_radar/encode4_maturity/plateau_onset_point.csv，row Gastrocnemius；bootstrap median −9.43，dbic_le_minus6_frac = 1.0）。−12.9 **通过** ENCODE4 内核的预注册门限：该内核（预注册 dd82fc3）的符号约定与 bulk 模块相反——ΔBIC = BIC(结构) − BIC(线性)，过线为 ≤ −6。 Bulk 模块（M3/M4）为 BIC(线性) − BIC(结构)，过线为 ≥ +6（肝 8.6）。**两约定要求的是同一件事：结构拟合相对线性零假设有 ≥6 单位 BIC 改进。**符号约定此前未披露、确实可致此误读，现已在 §2.1 一次性披露（"Sign convention, disclosed once and applicable throughout"）。
2. **触边问题**：拟合域含全部 7 个时间点（PND4→18 月），平台起点模型为单断点；CI [0.833, 2.0] 上界 2.0 月是**断点 CI 的上分位**而非拟合域端点（bootstrap break CI，plateau_onset_ci.csv）。CI-only 纪律下不报点估计，触边检查（t_ci_flags）通过。
3. **n=2/点**：属实，稿件按预注册描述性条款执行并全文标注；**摘要此前确实未带限定词**，已补（"descriptive grade"）。
4. **肝 CI 门限统计**：此前正文未报，已补（§5.5 + 附录 C 行 8：ΔBIC vs 线性 **85.9**、bootstrap 成功率 **1.0**，工件 results/m6_radar/liver_dev/liver_dev_plateau_ci.csv——探索性等级维持）。
5. **"bootstrap 100%" 的定义**：= bootstrap 复样中 ΔBIC ≤ −6 的比例（dbic_le_minus6_frac = 1.0，B=500、核级重采样）；**动物级方差不可估（n=2）**已在 §5.5 与局限 7 明示。定义已写入附录 C 行 6。

### M2. 脑侧无测量的"收敛" — **部分接受；两处审稿误读澄清**

1. 标题与全文自始为 **≈2 月**（见阻断级 1 的乱码解释），"≤" 主张不存在。
2. "bracketing from below" 确为自相矛盾措辞，**已撤换**为 "both lying below and direction-consistent with the ≈2-month anchor"。
3. 收敛主张已按审稿意见收窄：§5.5 收敛声明明确**两翼 CI 属外围组织、不顶替脑侧定义、脑侧 CI 不可估（E3: 0/2）**，完成点 ≈2 月获得的是"锁定判据下首个转录组级方向互证"而非脑侧约束。cortex 数据形态也已如实改写：皮层 func 非单调（PND10 峰、PND36 谷），2 月处于谷后回升段——"2 月仍陡升"的过强表述已撤（§5.5 Brain 条目）。

### M3. Gate 1 数字不自洽 — **属实，已按要求补齐**

§3 Gate 1 增补"Definitions and provenance"段 + 附录 C 行 1：δ_noise = 各龄点组均值 leave-one-out SD 的跨龄最大值（仅 3 月点 n=3 达标）、δ_bio = 10%×|首末龄均值跨度|（1→21 月，跨度 49.5），单位为秩中心化 func 分数，工件 results/m2_func_scrna_pilot/liver_scrna_loo_vs_deltabio.csv row 2。审稿人指出"相差 2–3 个数量级，必然是不同归一化"——**判断正确但不完整**：两对数字算在两种数据结构上（单细胞 droplet 伪批量跨度 ≈50 vs bulk ≈1235 秩单位），各自内部自洽，且 **bulk 侧同门槛同样不过**（results/m2_liver_bulk/loo_noise_vs_delta_bio.csv，M/func 行：δ_noise 716.1 vs δ_bio 123.5）——"噪声淹没"在两种结构上均成立。同一 func 维度仍支撑组成效应结论的原因：Kupffer/NK 区室下降是**单调、细胞类型特异的趋势陈述**（效应量远大于其区室内噪声），不是断点主张；门槛只封断点估计（§3 Gate 1 已写入此解释）。

### M4. 点估计落在自己的区间外 — **报告缺陷属实，已修；审稿人的数值推断不成立**

核实工件：**157.4/月是 PND4–PND25 窗口的月斜率**（polyfit，x 以月计，plateau_onset_point.csv slope_PND4_PND25 列），**不是**"PND4→2 月总增量"——原文 "PND4→2-month slope" 的窗口标注错误才是根源，已改为 "PND4–PND25 monthly slope"。审稿人"157/1.867≈84"的推断不成立（1.867 月既非 PND4–PND25 跨度 0.7 月、也非任何窗口）。真实缺陷更深处：**点估计 157.4 落在自身 bootstrap CI [80, 121] 之外**——因点估计用文库级未加权均值、CI 用核池化重采样，聚合口径不一致；已按 as-is 纪律在 §5.5 如实披露（"an aggregation-scheme mismatch recorded as such"）。

### M5. 探索性结果承重 — **接受，已修**

§5.4 内部一致性论证（iii）处肝 CI [4.5, 16.5] 现标注 "exploratory grade, §3"、"order relation holds, at exploratory grade"；该序关系不再作为确定性论证使用，GTEx 肝 ρ=−0.152 的探索性等级维持不变。

### M6. 保守带构造 — **部分接受**

人类带上界 25 岁来自结构性判据的问题：保守带的设计本意即"承载定义歧义的残余不确定性"（§5.4：端点集扩张或双标志数据到达时收窄），结构成熟读法在正文已明示为带的上界来源而非完成点定义本身。**endpoint 表（每端点窗口/物种/性别/文献/T* 贡献）列为投稿前 SI 增补项**（§5.4 已有端点窗口文字版；敏感性表 docs/endpoint_sensitivity.md 已含"去任一端点→T* 变化"行）。小鼠带下界 1.4 月的推导同样在 SI 表中展开。图形摘要与正文的 "≈2 mo" 记号已一致（乱码修复后无分歧）。

### M7. 功效分析 — **已执行（本轮新增）**

新增 M7 模拟模块（notebooks/m7_power_sim/power_sim.py；results/m7_power_sim/；docs/m7_power_sim_report.md；种子 20261213，每幅度 B=300，残差自助注入，门槛与各模块冻结判据逐字一致）：
- **小鼠轴（n=4/龄 × 10 龄）**：单断点（膝型，平台起点在域中点）终端偏离 **< 4×残差SD** 时 17/17 器官检出概率均 <80%（2σ 处仅 0.19–0.33）；双断点 tent 形 MDE ≈3σ。4σ≈1,300–3,200 秩单位，与各轴全龄跨度同量级。
- **GTEx（逐样本，bin n≥3，与 M4 内核 BIN_MIN_N=3 一致）**：膝型 MDE 1.5–3σ（中位 2σ）；低功率端肾/肝/脑/小肠/脾的 2σ 检出概率 0.46–0.76。
- 入稿：§3 Gate 2 与 §5.2 的阴性结论均改写为**有边界的阴性**（bounded negatives），并回填附录 A R5"功效是量化输出"的承诺。审稿人"GTEx 每组织仅 5–6 个 bin 中位数、分段回归检出力天然很低"——模拟显示逐样本大 n 设计功率并不低（多数组织 1.5σ 即可达 80%+），但阴性结论确需 MDE 限定，现已补。

### M8. 检索协议 — **已执行（本轮新增）**

新增 PRISMA 式协议文档 **docs/radar_sweep_protocol.md**（信息源、纳入门限、重开条件、五轮逐数据集裁决表）+ EN 稿附录 B 摘要表。两个疑点：
1. **PanSci**：审稿人前提有误——**PanSci 并未被用于联合曲线**。执行的联合曲线（results/m6_radar/brain_plateau_joint/joint_curve.csv，9 点）成年段数据源是 **TMS FACS 脑（3/18/24 月）**；PanSci（脑 3/6/12/16/23 月，有重复）在 R3 登记为可执行联合候选但未加载执行（kernel v1–v7 无 PanSci 行，kernel log 零命中——原稿 §5.5 "+ PanSci" 的表述不实，**已改**）。密度断言（4–18 月域 <3 实测点）确实只约束 ENCODE4 内合成（0.13–2 月 + 18 月空档），**不阻断 PanSci 合成**；任何跨源合成的第一前提是量纲核验（执行例已证伪直接拼接：+81% 跳变、ΔBIC=2.28），PanSci 的同类核验未执行、登记为后续路径。
2. **PsychAD**：审稿人写"0–17 岁"，实为 **0–97 岁**（284 供者、1.3M 核，bin 含 12–19/20–39 岁）。不闭合 v1 的原因一句话：**数据需 AD Knowledge Portal 注册 + DUA 协议获取（非完全开放），且 bin 内逐供者精确年龄分布未核实（18–25 段可能稀疏）**——是获取与密度问题，非面板/模态问题（面板与模态均适用）。已写入协议文档 §3 与附录 B。
3. 措辞："does not exist" → "we did not identify"已全文执行（EN 摘要/§6/§6.1；中文稿同步——中文稿自己的措辞铁律此前也被违反，一并修正）。

### M9. W 观测量 — **接受，已补可证伪域**

§5.7 新增预先声明的可证伪域：任一高等级物种实测 W/寿命 **>25%（或 <0.1%）** 即推翻前额叶窗口解读并触发完成点定义重审；观测带 0.7–12% 内该解读为候选而非发现。"末位成熟功能为前额叶-执行功能是文献共识、本稿增量在跨物种一致性组织"——与 §5.7 原有等级声明一致（"first-generation literature-anchored, not independently tested by this paper's data"），措辞已再对齐。

### M10. 与 DNAm 钟的关系 — **接受（降格版），已补**

§1.1 增补定位注记：当前重编程实践的操作性年龄坐标是 DNAm 时钟而非转录组轴；本文定位交付的是未来干预研究的粗粒度发育坐标——**本文自己记录的转录组分数噪声/组织特异性/跨模态不连续（§3、§5.5）正是不用它做剂量计的理由**。此为无引证的立场句（不引入未核验文献）；"未成熟个体重编程过冲"失败模式句保持为动机陈述、不加伪引证。重编程文献实例与 clock 对比段列为 v2 扩展。

### M11. 数字→工件映射 — **已执行（本轮新增）**

EN 稿新增**附录 C（Number-to-artifact map）**：12 行承重数字 → 工件路径·行·列 → 定义（含 δ_bio/δ_noise 计算式）。commit 链/kernels/Zenodo DOI 对应关系在 §8（concept DOI 10.5281/zenodo.25146921 / version 25146922，tag 对齐 HEAD）。**基因清单**：44 基因肝型 FUNCTIONAL_MARKERS 与 16 基因突触子集定义于版本化 utility kernel 源码 notebooks/m2_assets_kernel/plato_assets.py（FUNCTIONAL_MARKERS 44 项、突触子集 16 项；文献标记基因构造），各批次 geneset_coverage.csv（results/m*/）记录逐基因覆盖率——投稿时作为 SI 表导出。**校验和**列待投稿包冻结时生成（Zenodo version DOI 即内容哈希锚）。

### M12. 引文 — **核实后采纳**

- Neuron 文献：审稿人正确。已改为 **Neuron 112(3), 421–440.e7 (2024), doi:10.1016/j.neuron.2023.10.024**（Epub 2023-11-17；经出版商页面核实），正文引用年同步改为 2024；中文稿出处 14 同步。
- Nat Commun 2023（Tervo-Clemmens）：核验无误，维持。
- 全量 31 条逐条核验与占位条目补全（PMC2715929、PubMed 12049488、Tanner 综述等）：**列为投稿前必做项**（bioRxiv checklist 第 4 步的投稿前自检范围）；审稿人"~33 条"计数与现稿 31 条的出入属乱码修复前的旧版差异。

---

## 三、次要问题（1–15）

| # | 回应 |
|---|---|
| 1 摘要超长 | **已修**：~600 词 → ~210 词，四段并一段，descriptive/exploratory 限定全保留，方法细节移正文 |
| 2 术语不统一 | **已修**（部分）：axis2-locked / seat_vacant_by_default / E2_early / radar sweep / axis2 均在首次出现处定义；maturation-completion vs maturity-completion 混用在投稿前通稿统一 |
| 3 Fig2 副标题 | **已修**："composition drives bulk" → "cell decline masked at bulk level"，与勘误措辞对齐 |
| 4 Fig2 制图 | **部分已修**：<4 点的稀疏序列改为仅标记不连线（不再隐含连续性，NK 2 点、myeloid/endothelial 孤点）；symlog 标尺保留（跨 4 个量级不可用线性）；误差棒与"flat across 1–21 月"的逐点均值 ± 范围列入投稿前图注增补 |
| 5 Fig1/3 信息缺失 | **已修**：面板逐格标注 ΔBIC；n=4/age 入图题；error bar = 跨样本 SEM（图注明示）；24.5–74.5 为正确值（64.5 是乱码吞位所致） |
| 6 wing CI 专属图 | 未做——列为投稿前 SI 增补（原始点 + 分段拟合 + CI 的双面板图；数据工件齐全：encode4_maturity/ 与 liver_dev/） |
| 7 FPKM 矛盾 | **已修**：改为"对样本内均匀施加的单调变换不变；FPKM 逐基因长度归一化不是此类变换——它重排基因间秩次"（EN/CN 同步） |
| 8 λ 敏感性 | 未做——列为 revision 二轮项（需重跑 health 管线 λ∈{0.5,1,2}；工件管线可复算） |
| 9 性别维度 | **已修**：局限 8 新增——完成点性别二态未检验，雌性 descriptive only，雌性侧复现列入规格表实验范围 |
| 10 新颖性 | **已修**："first transcriptome-level measurements" → "first plateau-onset intervals measured under our locked criteria"；§5.5 同步收窄 |
| 11 Calico 细节 | 部分——正文保留一句带过（§4），动物列不一致/join rate 细节表列投稿前 SI（工件 results/m5_calico/ 齐全） |
| 12 GTEx 细节 | 部分——协变量处理（性别/RIN/批次）与过滤标准指针列入投稿前 SI（M4 kernel 与 geneset_coverage.csv 为工件） |
| 13 α=0 警告 | 正文与图表 legend 已带禁止引用警告；投稿图包复核 |
| 14 Appendix A 体例 | 维持——附录 A 是预注册的 red-team 预答辩（docs/review_simulation.md 为 SI 全文），体例属稿件设计而非疏漏；"局限与预期批评"段由 §7 承担 |
| 15 题目过长 | 用户决定项——现题已在 v1.5 改版时定向（正向先行主张 + 审计副题），精简版备选："A first-generation localization of the maturation-completion point, and a preregistered audit of why public data cannot do better" |

---

## 四、主张–证据对照表的回应

- 行 1（"≤2 月"）：原文为 ≈（乱码所致），无主张变更。
- 行 3（肌 CI"违反自家门限"）：不成立——ΔBIC −12.9 过 ENCODE4 内核门限（M1 详述）；n=2 描述级限定已入摘要。
- 行 5（Gate 4/雷达"实为数据不存在，重述即可"）：同意，措辞已按"未识别"重述（M8）。
- 行 6（W"需给出可证伪域"）：已补（M9）。
- 行 7（组成效应对"建议提升位置"）：接受其地位认定；结构上它已是 §1.2 贡献 3 + §3.1 + Fig2 的三重入口，提升至标题级属路径 A 的范畴，不采纳（见总立场）。

## 五、遗留项清单（诚实声明）

投稿前必做：作者信息/占位符补全（阻断级 2）、SI 三件（endpoint 表、wing CI 专属图、Calico/GTEx 细节表）、参考文献全量核验、基因清单 SI 表导出。二轮 revision 候选：λ 敏感性、DNAm clock 对比段。判据、数值结论、预注册裁决：**零改动**（全部修复均为表述/披露/图形/新增分析层）。

---

*回应文档生成：2026-12-13，对应仓库 commit ad5c370 及其后的图表标注修复提交；所有工件路径可在 https://github.com/inewme/plato 复核。*
