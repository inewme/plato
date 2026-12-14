# PanSci/GSE212606 脑联合曲线：metadata blocker 登记（prereg branch (d)，2026-12-14）

预注册：docs/pansci_prereg.md §2–§3（判据一字未改）；reopen 激活记录 §7（commit 5012e3e）。Kaggle kernel `plato-m8-pansci-joint` v1–v8（修正链逐版登记：log kwarg、GSM 前缀匹配、TextIOWrapper kwarg、列名 token、MatrixMarket 格式适配、/tmp 目录）。本文件登记 kernel v8 的 blocker 判定为**真实 branch (d)**（此前 v3 的 branch-d 标签是代码误触发，已登记区分）。

## 已核实的事实（侦察级，非分析）

1. **数据可达性**：13.74 GB RAW.tar 下载与成员结构全部确认（3 个核心文件：RNA_cell_annotation.csv.gz 1,469,111 核 × 17 列、RNA_gene_annotation.csv.gz 55,416 基因、RNA_gene_count.txt.gz = MatrixMarket 坐标格式 55416×1469111、1,217,134,367 非零项）。目标基因行提取路径已打通（annotation 行序+1 = 矩阵行号；检出深度由 annotation 自带 `Gene_count`/`UMI_count` 列直接提供，无需全矩阵扫描）。
2. **metadata 不可达（blocker 本体）**：逐层核查后，年龄/基因型字段在所有轻量入口均不存在——
   - RNA_cell_annotation.csv：17 列中无 age/genotype；`sample` = `EasySci_<plate编号>.<RT条码>`（plate 1–192 ↔ SRA RUN alias `GSM6538356_r1..r192` 已确认）；
   - SRA biosample attributes（SRX17414909 实证，716 KB XML）：TAG 仅 collection_date(=missing)/geo_loc_name(missing)/source_name/strain/tissue——**无 age、无 genotype**；
   - GSE247719 suppl：无独立 metadata CSV（13 组织级 h5ad 不含脑；脑 metadata 只在 29.8 GB 合并 h5ad 的 obs 内）。
3. **v6 的 kept=37047 为 plate 编号巧合性误判**（plate 003/006/012/016/023 被误当月龄 3/6/12/16/23），已按 as-is 纪律登记为偏差，未产生任何分析结果。
4. 修复链中两次代码误触发 branch (d)（v3 成员名匹配、v7 目录缺失）均与 v8 真实 blocker 明确区分登记——预注册的四分支语义未被污染。

## 剩余路径（作者侧，均未执行）

1. **PanSci 论文 SI 表**（Lu et al., Cell 2023, PMID 37774676）——若 SI 含 cell/sample-level metadata（age/genotype），下载后按预注册 §2–§3 一次性执行（此为最优先 reopen 侦察点）。
2. **29.8 GB 合并 h5ad 的 obs 流式读取**（HTTP range + HDF5 局部读取实验性强）。
3. **作者联系 Cao lab** 获取 plate→animal 映射表。

## 结论

预注册判据（尺度兼容三门槛 + 联合拟合）从未被执行——blocker 在输入 metadata 层，与分析判据无关。脑侧平台起点 CI 维持不可估（E3 0/2 维持），论文各判定零改动。reopen 条件不变：任一路径使 plate→age/genotype 映射可达时，按 §2–§3 一次性执行。

## 终局更新（2026-12-15）

本 blocker 已被解除并被执行结果取代：合并 h5ad obs 提取（GSE247719，162.5 GB 稀疏文件技术）+ plate|RT 全键 join（Sex 交叉验证 1.0000）闭合了 metadata 映射链；SI 表路径经核验无 plate 键（si_raw/PROVENANCE.md）；Cao lab 联系路径未触发。§2–§3 已按 reopen 条件一次性执行，结果 **branch (a) a_incompatible**（g1 检出深度 FAIL：PanSci 脑核级检出中位数 549 vs ENCODE4 3–8k）——"跨源拼接再次不成立"（第二例），脑侧平台起点 CI 维持不可估（ENCODE4 内部 E3 0/2 维持；跨源联合第三次尝试仍未产生可估 CI）。执行记录见 docs/pansci_prereg.md §9。
