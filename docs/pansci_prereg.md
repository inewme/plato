# PanSci/GSE212606 脑联合曲线预注册（post-review registered; one-shot 纪律）

日期：2026-12-13。状态：**预注册冻结，执行被下载规模 blocker 阻断（如实登记，未执行）**。本文档是独立复审项 M3 的交付物：脑侧平台起点 CI 是两翼 CI 之外唯一缺口（E3 0/2 不可估；两翼 CI 属外围组织不顶替脑侧定义），PanSci 脑伴生系列提供 3/6/12/16/23 月五点，是当前唯一已登记的联合候选。按 one-shot 纪律：**本文档先于任何下载与计算 commit**；若未来数据可达，按本文档执行一次，不再修改判据。

## 0. 侦察结论（先于本文档完成，仅登记事实，未做任何分析）

GEO 页面核实（2026-12-13）：

| 路径 | 文件 | 大小 | 内容 |
|---|---|---|---|
| GSE212606（脑伴生系列，EasySci，含 AD 模型基因型） | GSE212606_RAW.tar | **12.8 GB** | per-sample CSV/TXT |
| GSE247719（主系列，官方合并 h5ad 说明明示 pool 自 GSE247719+GSE212606，含脑） | GSE247719_20240213_PanSci_all_cells_adata.h5ad.gz | **29.8 GB**（gz） | 全组织合并 h5ad |
| CZ CELLxGENE Discover | — | — | **无 PanSci 条目**（curation/v1/datasets 全量 2306 条中无 "PanSci"/"Panoramic" 命中，2026-12-13 核实） |

预注册的可行性门槛：单文件下载 ≤ 2 GB。**两条脑数据路径均超门槛一个数量级 → 登记 blocker，不硬试**（判定规则先于侦察写入工作记录，侦察仅提供数值）。

## 1. 目标与假设（预注册）

- **目标**：若尺度兼容成立，以 ENCODE4 皮层（0.133–2.0 月，6 点）+ PanSci 脑 WT（3/6/12/16/23 月，5 点）构建 9–11 点联合成熟曲线，按冻结判据测脑 func 平台起点 CI——全新测量交付物，等级 **post-review registered**（如执行成功，入稿须完整等级标注）。
- **预注册预期（四分支）**：
  - (a) 尺度兼容检查失败 → 依 ENCODE4+TMS-FACS 先例（+81% 跳变、ΔBIC 2.28、跨源拼接证伪）登记"跨源拼接再次不成立"，脑 CI 维持不可估（这是合法结果，且为第二例跨源量纲证据，价值如实报告）。
  - (b) 兼容且联合曲线支持平台 → 平台起点 CI 落于 0.133–3 月窗，报告 CI 与门槛统计量（ΔBIC、bootstrap 成功率），CI-only 纪律同全文。
  - (c) 兼容但 PanSci 段 3 月仍未平台 → 平台起点 > 3 月——将**修正脑侧锚**（≈2 月为文献锚、实测更晚）；按 as-is 纪律如实报告，不得为保锚而调判据。
  - (d) 执行受阻 → blocker 登记（当前状态）。

## 2. 尺度兼容检查（Step 0，先于任何联合拟合）

1. **核级检出基因数分布**：PanSci 脑核级检出基因数 vs ENCODE4 核级（3–8k，encode4_maturity 工件口径）——分布中位数/IQR 对比；若 PanSci 中位数低于 ENCODE4 下四分位 2 倍以上 → 判"检出深度不可比"。
2. **面板秩占位**：皮层 synaptic 16 基因面板（冻结集，同 enc4_maturity_v1.py Cortex 行）在两数据的核级 rank_score 分布对比——同面板分数的分布形状（均值/四分位）须同量级；跨源中位差 > 1 个面板秩单位跨度 → 判"量纲不可比"。
3. **拼接跳变检验**：2.0 月（ENCODE4 末点）与 3 月（PanSci 首点）交界处跳变幅度 vs 各源内部相邻点步长——跳变 > 3× 内部最大步长（ENCODE4+TMS 先例为 +81% 跳变）→ 判"跨源拼接不成立"。
4. 三项任一失败 → 走分支 (a)，不进入联合拟合。

## 3. 预指定分析（仅当 Step 0 全过）

- **子集**：PanSci 脑 WT（非 5XFAD、非 APOE4/Trem2R47H）核；脑区全脑汇总与皮层子集分别报告（EasySci 全脑，含嗅球等；皮层子集以 metadata 解剖标签界定，界定规则执行时冻结、先于打分）。
- **面板**：Cortex synaptic 16 基因（冻结集不变）；singscore 型核级 rank_score、秩中心化 (ndet+1)/2，管线同 utility kernel plato-plateau-assets。
- **聚合**：核池化 per-animal mean（PanSci 逐动物可用时）或 per-sample mean；两性别分别与合并两条曲线都报告。
- **拟合**：线性 vs 单断点 plateau（模型、BIC 公式、断点网格 = 联合曲线内部时点——与 ENCODE4 内核同构造）；符号口径 **ΔBIC = BIC(structured) − BIC(linear)，过线 ≤ −6**（ENCODE4 内核约定，一次性披露）。
- **CI**：bootstrap 按源分层重采样（ENCODE4 核级重采样 B=500、PanSci 核级重采样 B=500 各自独立后合并排序），报告 break CI 与 ΔBIC ≤ −6 成功率；CI 宽度 > 0.6×span 或触边照常判 inestimable。
- **一次性**：全部判据以本节为准执行一次；任何偏差记 deviation，不得迭代调参。

## 4. Blocker 登记与作者侧选项（当前状态：未执行）

**Blocker**：脑数据最小可行路径 12.8 GB（GSE212606 RAW.tar）或 29.8 GB（合并 h5ad gz），均超预注册可行性门槛（≤2 GB）；CZ CELLxGENE 无标准化条目。按判定规则登记 blocker，不硬试——硬试大体积下载违背"失败不重试堆叠"的会话纪律，且无执行环境保障（本地内存/磁盘无法承载 30 GB 级 h5ad 的核级流式打分保障）。

**作者侧选项（列出，不由 agent 代决）**：
1. Kaggle dataset 上传通道（此前 M2 期间 GCS 直传不可达、utility kernel 路线为替代；12.8 GB tar 上传受 Kaggle 数据源配额与网络时限约束，成功率未知）。
2. 分块下载（FTP 断点续传 12.8 GB tar + 逐 sample CSV 流式打分，本地磁盘需 ≥40 GB 余量；耗时以小时计，网络代理 7890 稳定性未验证长连接）。
3. 合作方/HPC 交接（按 spec_future_data.md 交接纪律，本文档即交接协议）。
4. 等待 CZ CELLxGENE 或第三方便携版收录（登记为 reopen 条件：任一路径 ≤2 GB 出现即按本文档执行）。

**Reopen 条件（冻结）**：上述任一选项使脑数据在 ≤2 GB 单文件或流式分块可达时，按本文档 §2–§3 一次性执行；执行前本文档不改一字（新增 deviation 记录除外）。

## 7. Reopen 激活与偏差记录（2026-12-13，先于 kernel 推送 commit）

- **激活**：作者裁决"能用 Kaggle 就用 Kaggle"+"该做就做"——选项 2 的"流式分块可达"经 Kaggle kernel 流式下载+流式扫描满足，按 reopen 条件进入 §2–§3 一次性执行。本节只登记激活与侦察情报，§2–§3 判据一字不改。
- **侦察情报（非分析）**：GSE212606 处理数据为**单一全量稀疏矩阵**（官方 file-descriptions 核实：RNA_gene_count.txt，行=基因、列=全细胞；另有 RNA_cell_annotation.csv 含细胞类型标注）——tarfile 流式边解压边扫描恰好适配（目标基因行提取 + 逐核检出深度计数），不落盘全矩阵。metadata 路线：RNA_cell_annotation.csv + SRA runinfo（PRJNA876264，192 RNA runs）；年龄/基因型列在 kernel 内自动匹配，**匹配失败即输出 blocker 工件、不硬试**（预注册四分支的 (d)）。
- **执行预算**：12.8 GB tar 流式扫描 + 1.5M 核计数 ≈ 1–2 小时 kernel 会话；Kaggle /tmp 无落盘需求。

## 8. 执行 blocker 终局登记（2026-12-14，kernel v1–v8 后）

按 reopen 条件执行尝试完成至 metadata 层即触发**真实 branch (d)**：数据可达性已全部打通（13.74 GB tar、MatrixMarket 格式、目标基因行提取路径、检出深度来自 annotation Gene_count/UMI_count 列），但年龄/基因型字段在 GEO annotation（17 列无 age/genotype；sample=EasySci_<plate>.<条码>）、SRA biosample attributes（实证无 age，collection_date=missing）、GEO suppl（无独立 metadata CSV）三层均不存在。逐版修正链与两次代码误触发 branch (d) 的区分、v6 plate 编号巧合性误判、剩余路径（论文 SI 表/29.8 GB h5ad obs/联系作者）全部登记于 results/m8_pansci_joint/pansci_blocker.md。**预注册判据 §2–§3 未被执行、一字未改**；脑侧平台起点 CI 维持不可估（E3 0/2 维持），reopen 条件不变。

## 9. 执行记录（2026-12-15，kernel v24 / Kaggle version 25，commit 2e841ec）

metadata blocker 经合并 h5ad obs 提取解除：GSE247719 合并 h5ad（162.5 GB，21,786,931 核 × 15 列）经稀疏文件技术（单遍 curl|zcat，仅写头 5 GB + 尾 15 GB，磁盘实占 ~21 GB）完整提取 cell 级 Age_group/Genotype/Gender/sample，与 GSE212606 annotation 按 **plate|RT 全键** join（obs RT 条码跨 plate 复用 ~25×，RT-only join 会错配；annotation Sex 交叉验证一致性 1.0000）。论文 SI 表（PMC NIHMS1929266，6 xlsx）经核验为动物级 EdU cohort、无 plate/条码键，不能替代 obs 路线（results/m8_pansci_joint/si_raw/PROVENANCE.md）。

**§2–§3 按 reopen 条件一次性执行，结果 branch (a) a_incompatible**：

- 子集：脑 WT（非 5XFAD）核 918,396；实际年龄档 03/06/21_months（3mo 354,842 / 6mo 306,537 / 21mo 257,017）；PCR_sample_name 逐档各 192 样本。
- 评分：全转录组核级 rank_score（enc4_maturity_v1 管线逐字：全检出基因内秩、面板均值秩 − (ndet+1)/2、面板检出 <5 计 NaN），MatrixMarket 全量 1,217,134,369 nnz 单遍扫描、选中列 745,831,866 nnz；核级评分有效率 345,945/918,396。
- **Step 0：g1 检出深度 FAIL**（PanSci 脑核级检出中位数 549 < 1500 = ENCODE4 下四分位 3k 的 2 倍；ENCODE4 口径 3–8k）→ 依 §2.4 判"检出深度不可比"，联合拟合不进入解释。g2 面板秩占位 pass（|中位差| 256.3 ≤ 跨度 785.3）；g3 拼接跳变 pass（155.7 ≤ 3×）。
- 分支 (a) 依 §1：登记"**跨源拼接再次不成立**"（第二例，先例 ENCODE4+TMS-FACS），**脑侧平台起点 CI 维持不可估**（ENCODE4 内部 E3 0/2 维持；跨源联合第三次尝试仍未产生可估 CI）。按 §1(a) 这是合法结果，作为第二例跨源量纲证据如实报告。
- 未进入解释的旁证（不得作为平台证据引用）：信息性联合拟合 ΔBIC = −4.85（未过 −6 线）、break=3.0 触网格首点、bootstrap 过线率 0.16；性别分曲线 F ΔBIC −7.17 / M −1.36 方向不一致。检出深度不可比（549 vs 3–8k）与核级评分有效率 62% 是这些数字不可解释的直接原因。
- deviation 清单：①年龄档位 03/06/21（实际）vs 3/6/12/16/23（预期）；②ENCODE4 bootstrap 样本级（冻结工件仅 per-sample means，非预注册核级）；③检出深度用 annotation Gene_count 列；④gate 2 在 per-sample-mean 层执行（ENCODE4 核级分布不在冻结工件）；⑤皮层子集 indefinable（obs 15 列与 annotation 17 列均无脑区标签），按 §3 报全脑。**§2–§3 判据文字一字未改。**
- 工件：results/m8_pansci_joint/{pansci_report.md, pansci_joint_fit.csv, scale_compat_pansci.csv, pansci_cell_scores.csv, pansci_sample_means.csv, kernel_v24.log}。
