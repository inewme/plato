# 脑 func 平台起点·联合分析预注册增补（v1，冻结后执行；母预注册 = encode4_maturity_preregistration.md dd82fc3）

- 触发：ENCODE4 v5 实测皮层 2 月仍在升（E3 不可估）+ 雷达扫查 3/4 命中 PanSci 脑缺口（30GB 不可行）与 BrainAgingSpatialAtlas（可执行）
- 冻结 commit：本文件提交哈希；kernel：williamhlq/brain-plateau-joint-v1

## 1. 联合数据（三源，跨队列合成合法性已裁决，配对非必要）

| 源 | 组织 | 时间点 | 单位 | 通路 |
|---|---|---|---|---|
| ENCODE4（v5 复用评分代码，仅 Cortex，重跑） | 皮层 | PND4/10/14/25/36/2 月 | 核 | Parse 196 包（复用 v5 稀疏管线） |
| BrainAgingSpatialAtlas_snRNAseq（CELLxGENE 直下，79,667 核） | 额叶皮层+纹状体 | 1/6/21 月 | 核 | h5ad 直下；仅雌性（3–5 只/龄，性别注记强制） |
| TMS droplet 脑（GSE132042，M1/M3 已核实的官方 processed 通路） | 全脑 | 1/3/18/21/24/30 月 | 核 | S3 逐动物/逐组织 processed |

- 品系注记（强制）：ENCODE4 = B6/CAST F1；BrainAging = C57BL/6J（雌）；TMS = C57BL/6N。跨队列拼接按品系分层敏感性（主分析 = 全并入；敏感性 = 仅 C57BL/6J+6N）。

## 2. 判据（全部沿用母预注册冻结条款）

- 脑 func 面板（16 基因，冻结不变）：Syn1, Snap25, Stx1a, Syt1, Dlg4, Homer1, Grin1, Grin2a, Gria1, Gria2, Camk2a, Bdnf, Slc17a7, Gad1, Gad2, Gabra1
- 评分：CP10K+log1p → rank_score（同构 v5）；聚合：核 → 样本 → 年龄点均值（多源按源内聚合后并入联合点列）
- 平台判定：M1 线性 vs M2 升-平两段 y=a+b·min(t,c)，ΔBIC≤−6；bootstrap B=500（ENCODE4=核级；BrainAging/TMS=细胞级，各源独立重采样）；CI 纪律同母版
- x 轴（月）：PND4=0.133, PND10=0.333, PND14=0.467, PND25=0.833, PND36=1.2, 2, 3, 6, 18, 21, 24, 30

## 3. 预登记预期（E1–E3）

- E1：联合曲线 0.13–2 月段上行（皮层升势复现，跨源一致）
- E2：3 月点（TMS）相对 2 月点（ENCODE4/PFC P84）平台化或仍升——二选一如实判
- E3：平台起点 CI 落在 (2, 6] 月内（若 3 月已平台）；否则 (3, 6]；若 6 月仍升 → "平台起点 >6 月，公共数据 12 月脑缺失段不可估"——三种结果都如实入档
- 交叉核验：1 月处 ENCODE4（PND36=1.2 月）vs BrainAging（1 月）两独立数据集 func 均值偏差；2 月处 ENCODE4 vs GSE298260 PFC P84（54,763 细胞，直下）偏差

## 4. 交付

- results/m6_radar/brain_plateau_joint/{joint_curve.csv, plateau_ci.csv, cross_validation.csv, figure.png, kernel_log.txt}
- docs/brain_plateau_joint_report.md；MANIFEST 终态；论文 v1.5 增补段
