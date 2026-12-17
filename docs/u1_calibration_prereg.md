# U1 同队列尺度校准敏感性预注册：面板内秩方案（post-review registered; one-shot）

日期：2026-12-15。状态：**预注册冻结，早于 kernel 推送与任何结果查看**。对应第二轮审稿意见 U1（第一轮 M3 遗留）："ENCODE4+TMS 的 rank-centering 断裂仍无同队列内校准敏感性（面板内秩、按检测深度分层、模态内 z-score 任选其一，预指定一次）"。用户裁决（2026-12-15）：**面板内秩方案**，一次预指定。执行路线：Kaggle kernel `plato-m8-u1-calib`（单脚本 Save & Run All 同纪律；PanSci 侧复用 m8_pansci_obs_probe.py v24 骨架：obs 稀疏文件提取 + plate|RT 全键 join）。

## 1. 目的与边界

第一例跨源失败（ENCODE4+TMS-FACS，秩中心化偏移 +81% 跳变）与第二例（PanSci branch (a)，g1 检出深度 FAIL）共用的评分管线是**全转录组核级秩中心化**（面板均值秩 − (ndet+1)/2）：该分数的尺度依赖核级检出基因数，跨队列检出深度落差直接映射为分数尺度落差。本敏感性以**面板内秩**评分（检出深度不变量）对两侧同口径重评分，回答单一问题：**跨源拼接失败（占位/接缝门槛与联合拟合）在多大程度上是评分方案的伪影，而非数据属性**。

**本分析不改变任何冻结判定**——判据、数值、裁决零改动纪律同 m1c；本模块只登记敏感性结果。若结果与冻结判定存在裁决级张力（例如面板内秩下联合拟合过线且 CI 可估），登记为"评分方案敏感性结果"，**不执行任何 verdict 回调**——是否据此修订脑侧 estimability 属用户裁决项，不在本预注册范围内。

## 2. 评分方案（冻结）

- **面板内秩核级分数**：对每个核，取面板基因中被检出者（k 个；检出 = 矩阵显式条目且计数 > 0），对这 k 个 log1p-CP10K 值在**面板内部**排序得秩 1..k，score = mean(秩) − (k+1)/2；k < 5 计 NaN（镜像冻结 ≥5 规则）。该分数只依赖面板内部表达序，与 ndet 无关——两队列用同一冻结面板 + 同一方案时分数**同量纲 by construction**。
  - **〔deviation ②，2026-12-16 用户裁决后替换〕上式数学退化**：mean(秩 1..k 的排列) ≡ (k+1)/2 恒成立，任何核的分数恒为 0（v1/v2 两次执行全部证实：全部时间点均值=0.0，ΔBIC 收敛于 ln(n) 指纹 ln7/ln6/ln10）。替换公式（**用户裁决"分数秩归一化"，2026-12-16 15:20 UTC+8**）：**深度归一化分数秩** score = mean(检出面板基因在**该核全部检出基因**中的 midrank)/ndet − 0.5（并列取 midrank；k < 5 计 NaN）——即冻结 enc4_maturity 统计量（面板均值秩 − (ndet+1)/2）按 ndet 归一化的版本，直接回答"秩中心化断裂是否被深度归一消除"。两侧同一冻结面板 + 同一公式。
- **ENCODE4 侧**：Parse 束矩阵，归一 log1p CP10K 同 enc4_maturity_v1 逐字；面板 = 冻结面板（Gastrocnemius 14 基因；Cortex/Hippocampus synaptic 16 基因，enc4_maturity_v1.py 冻结行，一字不改）。束元数据同源（enc4_mouse_metadata_fixed.csv，technology=Parse）。
- **PanSci 侧**：GSE247719 合并 h5ad obs 稀疏文件提取（v24 参数逐字：头 5 GB + 尾 15 GB）+ GSE212606 RAW.tar annotation 按 **plate|RT 全键** join（Sex 交叉验证 < 0.90 → blocker）；脑 WT（Organ_name=Brain 且 Genotype=WT）实际年龄档 **3/6/21 月**（v24 实测；预期 3/6/12/16/23 的 deviation 已登记，判据不变）；面板 = 同一 synaptic 16 基因冻结集；MatrixMarket 单遍流式扫描只收集面板行条目（raw counts，检出 = 显式条目且值 > 0）。

## 3. 两个子分析（判据冻结）

### S1 同队列（ENCODE4 内部）：评分方案敏感性

- 组织：**Gastrocnemius、Cortex、Hippocampus**（肌 + 脑两翼；脑侧覆盖 E3 全部两个组织）。
- 聚合：束级（bundle/sublibrary）核均值 → 时点均值（同冻结管线）；两性别分别与合并。
- 拟合：线性 vs 单断点 plateau，ΔBIC = BIC(structured) − BIC(linear)，**过线 ≤ −6**（ENCODE4 内核符号，一次性披露）；断点网格 = 内部时点 x[1:-1]；BIC 公式 `n·ln(SSR/n) + k·ln(n)`。
- bootstrap：核级 B=500（种子 20261215），逐束全量有放回重采样后按时点池化；break CI = 2.5/97.5 分位；**宽度比 = CI 宽 / 断点候选域跨度**（候选域 = 内部时点跨度，§1.5 更正后口径），**严格 > 0.6** 判过宽；触候选域边缘 → 网格删失/inestimable；CI-only 纪律同全文。
- 对比对象：results/m6_radar/encode4_maturity/ 冻结工件（全转录组秩口径）——ΔBIC/break/CI 并列展示，只作描述性对照，不构成任何回调。

### S2 跨源（ENCODE4 cortex vs PanSci 脑）：同口径重评分校准

- 门槛（语义沿用 pansci_prereg §2，作用于面板内秩分数）：
  - **g1 检出深度**：annotation Gene_count 中位数 vs 1500 阈（= ENCODE4 下四分位 2 倍）——**照报，但不作为本敏感性的分支判据**（数据属性、评分方案不变量，v24 已判 FAIL）；登记为解释上下文。
  - **g2′ 面板内秩占位**：两侧 per-sample 均值的跨源中位差 vs 池化 per-sample 均值跨度；中位差 > 跨度 → 量纲不可比。
  - **g3′ 拼接跳变**：|enc 2.0 月 − pansci 3.0 月| vs 3 × max(各源内部最大相邻步长)。
- 联合拟合（g2′/g3′ 全过才进入解释）：enc cortex 6 点（0.133–2.0）+ pansci 3 点（3/6/21）；合并 + 两性别；判据同 S1（ΔBIC ≤ −6、断点网格 = 联合曲线内部时点、候选域 = 内部时点跨度、CI 宽度比严格 > 0.6 / 触边 → inestimable）。
- bootstrap（源分层）：ENCODE4 核级 B=500（束内）+ PanSci 核级 B=500（(age, sample) 内，聚合保持）各自独立后合并——v24 deviation ②（enc 侧降为样本级，因冻结工件无核级分布）在本内核自然解除（本内核自算 enc 核级分数）。
- **分支定义**（语义沿用 pansci_prereg §1 四分支，作用于本敏感性）：
  - **(a′) calibration_robust**：g2′/g3′ 任一失败或联合拟合不过线 → 跨源拼接失败对面板内秩评分**稳健**——第二例失败的"不可校准份额"为主，失败非评分伪影。
  - **(b′) calibration_sensitive**：g2′/g3′ 全过且联合拟合过线 → 先例接缝失败可归因于秩中心化评分方案（登记"尺度断裂存在可校准的评分方案份额"）；CI 报告为 **sensitivity-grade 条件区间**，其交付地位（是否据此改变脑侧 estimability / branch (a) 登记）**不自动生效**，列用户裁决。
  - 分支标签只登记，不改稿。

## 4. 预注册预期（先于结果查看冻结）

- **P1（S1）**：面板内秩分数下成熟曲线的形状与冻结工件同向（发育期上行、平台后平坦）；若任一组织的平台判定或断点位置相对冻结工件翻转，如实登记为"评分方案敏感"——这正是敏感性分析要暴露的量。
- **P2（S2）**：g1 检出深度照报不变（预期中位数 ~549，仍 FAIL）——本敏感性不预期改变数据属性；问题的答案集中在 g2′/g3′ 与联合拟合。
- **P3（S2）**：v24 全转录组秩口径下 g2 曾 pass 而 g1 FAIL；面板内秩下若 g2′/g3′ 全过，则跨源失败被分解为"评分方案项（可校准）+ 检出深度项（不可校准）"两部分，如实登记分解；若 g2′/g3′ 仍失败，则接缝失败与评分方案无关（纯深度/生物学落差）。
- 任何不符按 as-is 纪律报告，不迭代调参。

## 5. 输出

- `results/u1_calibration/{enc4_panelrank_bundle_means.csv, enc4_panelrank_verdicts.csv, enc4_panelrank_ci.csv, calib_gates_pansci.csv, calib_joint_fit.csv, calib_report.md, kernel 日志}`
- 本文件追加 §6 执行记录（deviation 清单同纪律：判据一字不改，偏差逐条登记）。

## 6. 执行记录

- **2026-12-15 20:26（UTC+8）**：预注册 commit dfcfd2f 冻结后，kernel `plato-m8-u1-calib` **version 1 推送**（Kaggle，Save & Run All）。脚本 notebooks/m8_u1_calib/m8_u1_calib.py：Part A = ENCODE4 三组织（Gastrocnemius/Cortex/Hippocampus）束级面板内秩重评分 + S1 判据（冻结工件数值内嵌对照）；Part B = PanSci v24 骨架逐字（obs 稀疏文件提取 + plate|RT join + Sex 交叉验证 0.90 门槛）+ 面板行-only MatrixMarket 扫描（检出 = 显式条目且 >0）+ S2 门槛/联合拟合/源分层核级 bootstrap。预计运行 ~3 小时（v24 实测 2.2 h + ENCODE4 束处理 ~25 min）。结果查看与工件归档在运行完成后进行（不轮询）；deviation 若发生逐条登记于本节，判据一字不改。

- **deviation ①（S1 完成、S2 日志函数崩溃，2026-12-16 登记）**：version 1 于 2026-12-15 12:26 UTC 启动；ENCODE4 602 束下载+处理 0 失败（耗时 ~5.05 h，较预算慢 ~4 h——束体逐个下载的共享带宽波动）；**S1 完整执行并写出工件**（enc4_panelrank_{bundle_means,verdicts,ci}.csv，results/u1_calibration/v1_run/）；随后 S2 在 PanSci obs 稀疏文件创建后立刻崩溃——`log()` 定义单参而 25 处调用点多参（首爆 L318 "on-disk size"），**S2 未执行任何实质计算**（PanSci h5ad 流式扫描未开始，无数据读取偏差）。修复：`log(*m)` 可变参签名（一处改动覆盖全部调用点，未触任何判据/拟合/评分代码），**version 2 于 2026-12-16 07:45（UTC+8）推送全管线重跑**；v2 于 2026-12-16 15:0x UTC 完整跑完（join Sex 交叉验证 1.0000、脑 WT 918,396 核）。v1 失败链如实登记，判据一字不改。
- **deviation ②（预注册评分公式数学退化，2026-12-16 登记 + 用户裁决替换）**：version 1（2026-12-15 12:26 UTC 启动）与 version 2（2026-12-16 07:45 UTC+8 推送，log() 可变参修复后全管线重跑、15:0x UTC 跑完，join Sex 交叉验证 1.0000、脑 WT 918,396 核）**均完整执行但结果全部无效**——预注册 §2 公式 score = mean(秩) − (k+1)/2 中"秩"是检出基因上 1..k 的排列，均值恒等于 (k+1)/2，**任何核分数恒为 0，与数据无关**。指纹确凿：全部时间点均值 = 0.0；ΔBIC 全部收敛于常数曲线下两拟合皆完美的 ln(n)——S1 三组织 ln7/ln6/ln10、S2 联合 ln10；g2′/g3′ 的 0.0 门槛值与 branch a_calibration_robust 输出均为退化伪影，不作任何解读。**本节 2026-12-16 早间登记的"S1 肌翻转（评分方案敏感）"结论随之撤回**——它是该 bug 的伪影，不是敏感性结果（撤回登记于 commit 568c0f5，本条为其更正）。v1/v2 工件（results/u1_calibration/v1_run/）保留为失效执行记录；v1/v2 的"逐值一致"系同一 bug 的确定性重放，不构成管线确定性证据。修复：**用户裁决"分数秩归一化"**（2026-12-16 15:20 UTC+8，选项含分数秩归一化/自相对值差/终止三项），替换公式见 §2 deviation ② 标注，判据（ΔBIC≤−6、网格、宽度比严格 >0.6、触边删失）与全部门槛语义一字不改。
- **deviation ③（v3 S1 有效 + S2 OOM + 列映射隐患修正，2026-12-16 登记）**：v3（2026-12-16 15:35 UTC+8 推送，分数秩公式）**S1 完整且有效**（非退化：ΔBIC 4.28/−19.33/−13.45 不同于 ln(n) 指纹）——Gastrocnemius **+4.28 不过线**（冻结 −12.9 过线；bootstrap 过线率 0.00，CI [2.0,2.0] 触网格边简并）、Cortex **−19.33 过线**（冻结 −0.34 不过线；brk 0.333、CI [0.333,0.467]、宽度比 0.080、过线率 1.00）、Hippocampus **−13.45 过线**（冻结 +1.36 不过线；brk 0.833、CI [0.833,1.2]、宽度比 0.239、过线率 0.824）；曲线形状核验（皮层 0.008→0.043 升后平台、海马平台、肌噪声平）与工件 results/u1_calibration/v3_s1_valid/ 归档。**S1 v3 结果 as-is 登记（P1 暴露量，不构成任何 verdict 回调；冻结肌 CI 与脑侧 estimability 维持）**：肌判定在分数秩口径下无结构支持（解读限定见本条末）、两脑组织在分数秩口径下获得强结构支持——肌翻转与脑翻转同向出现，读法为"该判定族的稳健性对评分口径敏感"，不可读作"冻结判定错误"；分辨率不对称限度（PanSci ndet≈549 每秩 ≈0.0018 vs ENCODE4 3–8k 每秩 ≈0.0003）作为解释上下文随 S2 一并登记。**S2 在 MM 全条目累积扫描 OOM 被杀**（"Killed"，2026-12-16 14:32 UTC，~12 亿行处——整文件缓冲区爆内存）。复查另发现 v1–v3 通用的**列映射隐患**：全局 colmap 假设 MM 列号 = annotation 全局行号，而 RAW.tar MM 文件逐 sample、列号文件内 1..n_cols——正确映射 = 该 sample 的 annotation 连续块 + 文件内偏移；v2 全零曾掩蔽该隐患（S2 三次执行均未到达能暴露它的阶段）。v4 修正：流式逐核评分（列变即冲刷，内存 O(单核)）+ per-file 偏移映射 + 四重校验（annotation 块连续且长度 = MM header n_cols；header n_rows = gene_annot 行数；**逐列矩阵 nnz vs annotation Gene_count 一致率 < 0.85 → blocker**；column-major 守卫）。v4 = S1+S2 全管线重跑（2026-12-16 23:5x UTC+8 推送，version 4），内嵌 v3 S1 数值确定性校验（预期 MATCH）；判据一字不改。S1 v3 数值已登记，v4 复跑仅作单一自包含执行与确定性确认，不构成新的结果查看。
- **面板检出 k 上下文（v1–v3 一致，随 S2 结果引用）**：ENCODE4 每核面板基因检出数中位 Gastrocnemius 1.92 / Cortex 2.02 / Hippocampus 2.17（面板 14–16 基因）——ENCODE4 Parse 核对冻结面板的检出**同样稀疏**（k<5 → NaN 规则后仅深检核子集入拟合；v3 S1 拟合入核数/bundle 中位 154–286）；与 S2 的 g1 检出深度照报义务同族。
- **deviation ④（v4 blocker 按设计触发：MM 文件名 = GSM 登录号，无外部映射，2026-12-17 登记）**：v4（2026-12-17 01:0x UTC+8 推送、07:39 COMPLETE，全管线 ~8h）**S1 完整复现并三组织确定性校验全 MATCH**（4.28/−19.33/−13.45、brk、CI 与 v3 逐值一致——ENCODE4 侧复现性由内嵌校验直接实证；工件 results/u1_calibration/v4_run/）；PanSci 侧 obs 提取与 join 与 v2 逐项一致（918,396 核、Sex 交叉验证 1.0000、per-age 354842/306537/257017）后在 MM 扫描起点触发 **BLOCKER（四重校验之一）**："MM file sample has no annotation block"（GSM6538356）——MM 文件名为 **GSM 登录号**而非 PCR_sample_name，且 GEO Sample title/SRA experiment title 均为泛化名（"EasySci-RNA, mouse brain"/GSM 号），**GEO/SRA 元数据层不存在 GSM→sample 映射**（2026-12-17 经 WebFetch 核验 GSM6538356 全记录）。blocker 按设计动作（写 calib_blocker.csv 后干净退出，无脏数据）。MM 列序→cell 的对应键只剩 tar 内部的 per-column 条形码证据（GEO 处理说明声明每 sample 有 cell annotation csv；tar 全局 annotation (1,469,111×17) 含 Ligation_barcode/RT_barcode 列）——修复前提是**先用只读探针 kernel 枚举 tar 成员并抽样检查 per-GSM cell-order 文件是否存在**（plato-m8-u1-tar-peek，2026-12-17 推送；下载 13.74 GB + 全成员列举 + 头部抽样，产出 tar_members.csv 与头部记录）；探针结果决定 v5 的映射设计（若 per-GSM cell annot 存在 → MM 列 i ↔ annot 行 i 直接序对齐 + 条形码一致性校验；若不存在 → 依全局 annotation 条形码计数与 MM nnz 的逐列对齐枚举候选映射并按一致性率 blocker 化）。v5 = S2-only 重跑（S1 侧工件已在 v3/v4 双重实证复现，S2 复用 v4 的 enc 分数输入，避免第三次 5h ENCODE4 重算——执行拓扑变化本身按 deviation ④ 登记，判据仍在 S2 段一字不改）。
  - **deviation ④ 修正案（tar-peek 探针推翻 v4 blocker 的设计前提，2026-12-17 登记）**：plato-m8-u1-tar-peek（v2，2026-12-17 10:5x COMPLETE，13.74 GB 下载 + 全成员列举 + 头部抽样，工件 results/u1_calibration/tar_peek/）确认 **RAW.tar 仅 13 个成员**：`GSM6538356_RNA_gene_count.txt.gz` 的 MM 头为 **55416 × 1,469,111**——全量 1.47M 核在**单一全局矩阵**中，`GSM6538356_RNA_cell_annotation.csv.gz`（1,469,111 行 × 17 列，列集与 v4 所读 annotation 全同）即其全局 cell annotation；其余成员为 exon/ATAC/人 hippocampus 副产物。故 deviation ③/v4 的"MM 文件逐 sample、列号文件内 1..n_cols"前提**错误**：列映射天然成立（MM 列 c ↔ annotation 行 c−1，行数与 MM n_cols 精确相等），v1–v3 的全局映射本就正确，v3 唯一致命缺陷只是 OOM 缓冲（v4 流式评分已修）。v4 的 blocker 是按"写入时的设计前提"动作的正确行为，但前提本身错判——如实登记。v5 设计：**全局映射（MM 列 c → pos_by_ann[c−1]）+ v4 流式逐核评分（保留）**，四重校验改写为：header n_rows = gene_annot 行数、header n_cols = annotation 行数、**列号严格递增守卫（column-major）**、逐列 nnz vs Gene_count 一致率 blocker < 0.85（此为行序对齐的实证检验——若行序不齐则一致率≈0）。ENCODE4 段限 **Cortex**（S2 联合拟合/门槛/源分层 bootstrap 预注册只消费皮层；S1 三组织已在 v3/v4 双重归档，肌/海马束不再重算），S1 段限 Cortex 且内嵌 v3/v4 数值确定性校验（预期 MATCH）。v5 于 2026-12-17 11:1x UTC+8 推送（version 5）；预计 ~5h。
  - **deviation ⑤（v5 MM 扫描完整成功但诊断日志行崩溃，2026-12-17 登记）**：v5 于 14:4x UTC+8 ERROR——但**MM 全条目扫描完整跑完**：总行数 1,217,134,368 = header nnz 1,217,134,367 + dims 行（全部消费，无剩余）；**逐列 nnz vs annotation Gene_count 一致率 1.000000（compared 918,396 / mismatched 0）——行序对齐（MM 列 c ↔ annotation 行 c−1）获实证检验通过，v1–v3 全局映射的结构正确性就此关闭**；345,945 核完成分数秩评分（k 中位 4.0）。崩溃点为**一行纯诊断日志**（`ann_gc[mm_ok]`：ann_gc 长 1,469,111 对 mm_ok 长 918,396 的索引范围错误——诊断输出 bug，非评分/判据代码；评分数据在内存随 kernel 终止丢失，S2 计算未开始，无脏工件写出）。修复：改用 `sel_det[mm_ok]`（n_sel 对齐，一处改动，纯诊断行）。v6 = 全管线重跑（2026-12-17 14:5x UTC+8 推送，version 6），预计 ~3.3h；判据一字不改。
- **v6 最终执行记录（2026-12-17 19:06 COMPLETE，version 6；工件 results/u1_calibration/v6_run/）**：
  - **校验链全过**：join Sex 交叉验证 1.0000（918,396 核）；MM 总行数 1,217,134,368（= header nnz + dims 行，全消费）；**逐列 nnz vs Gene_count 一致率 1.000000 复现**（行序对齐实证）；ENCODE4 Cortex 段 S1 与 v3/v4 **第三次逐值一致**（ΔBIC −19.33、brk 0.333、CI [0.333,0.467]、过线率 1.00——内嵌确定性校验 MATCH）。
  - **S2 结果：branch = a_calibration_robust**。g1 检出深度 CONTEXT（549 < 1500 FAIL，评分不变量数据属性，非分支判据，照报）；**g2′ 过线**（|PanSci 样本均值中位 0.00582 − ENCODE4 束均值中位 0.03880| = 0.0330 ≤ span 0.0755）；**g3′ 过线**（接缝 |0.04139 − 0.00660| = 0.0348 ≤ 3× 最大内部步长 0.0279 = 0.0838；接缝/内部步长 = 1.25，残余偏移如实报告）；联合拟合 ΔBIC **+1.17 不过线**（break 6.0 触网格上沿）、源分层核级 bootstrap（B=500）过线率 **0.00**、断点 CI [0.333, 6.0]、宽度比 0.321、**触边 → 删失，inestimable = True**。PanSci 侧分数平坦（3/6/21 月：0.00660/0.00745/0.00383，无上升-平台结构）。
  - **归因登记（回应审稿人问题的最终答案）**：v24 的跨源尺度跳变（+81% span）**大部分确系评分方案的加性中心化伪影**——深度归一后 g2′/g3′ 双过线，"可校准份额"实证成立；残余偏移（接缝 1.25× 内部步长、PanSci 分数量级 ~0.006 且平坦）归因**检出深度/秩分辨率不对称**（PanSci ndet 549 → 每秩 1/549 ≈ 0.0018 vs ENCODE4 3–8k → 1/3000 ≈ 0.0003；k 中位 4 的浅检下面板信号被深度截断）——g1 FAIL 不变，属**不可校准份额**。校准后脑侧平台起点 CI 仍不可估（删失），第二例跨源失败的归因由"整体不成立"细化为"**评分方案项（已校准消除）+ 检出深度项（数据属性，不可校准）**"。冻结 verdict 全部维持，零回调。
  - **deviation ⑥（性别分拟合跳过，2026-12-17 登记）**：report-only 的分性别点拟合因大小写前缀匹配 bug（"FEMALE".startswith("Female") 恒 False）被跳过——无门槛/分支影响，修复平凡（sx.upper()），重跑与否列用户裁决项；v6 工件照常交付。
  - 用户裁决项汇总：① 肌判定是否加评分方案敏感性脚注（S1 三组织翻转的稿件化）；② 本归因（校准份额/深度份额分解）是否入稿 §5.5/附录；③ deviation ⑥ 性别拟合是否补跑；④ 脑侧 CI 删失表述是否随 U1 结果更新附录 B/C/D 措辞。判据、数值、冻结裁决零改动。
