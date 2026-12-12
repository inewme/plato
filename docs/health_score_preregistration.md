# 健康度评分预注册（Health = func − λ·Inflammation，方案 2）

日期：2026-12-12。状态：**判据先行冻结，本文件 commit 后才允许推送计算 kernel**（沿用 m2_method_registration 时间戳纪律）。

## 动机与定位

用户指出"年龄 ≠ 衰老"：aging 轴由随年龄单调变化的基因集构造，"线性上升"部分是构造使然。逃逸年龄等价性的唯一途径是引入非年龄锚。本模块将"活力"第一次赋予独立于年龄极性的形状定义：**健康度 = 功能程序 − 炎症程序**（两个独立基因程序的合成量）。

**等级预设：描述性重编码**。不新增主张、不改四门槛结论；产出供论文 §5 增补小节与规格表"活力端点"草案引用。

## 冻结条款（commit 后不可改）

1. **炎症基因集**：SASP/炎症核心 24 基因（Coppé et al. 2008/2010 SASP 核心 + 炎症小体，小鼠官方符号）：
   `Il6 Il1a Il1b Tnf Ccl2 Ccl5 Ccl7 Ccl8 Ccl11 Cxcl1 Cxcl2 Cxcl5 Cxcl10 Mmp3 Mmp9 Mmp12 Mmp13 Serpine1 Timp1 Igfbp3 Igfbp4 Mif Ptgs2 Nlrp3`
   与 FUNCTIONAL_MARKERS 的交集将在 kernel 内报告（预期 0）。
2. **管线**：与 M2/M3 完全一致——GSE132040 bulk 原始计数 → CP10K + log1p（norm_log）→ singscore 型 rank_score；17 器官 × 10 年龄点（1–27 月）；健康度 = func_score − λ·infl_score（rank 单位）。
3. **λ 主设定 = 1**；敏感性 λ ∈ {0.5, 2}。λ 不经数据选择，主设定一次性报告。
4. **判定判据**：沿用 m2_method_registration §1/§2 冻结判据（ΔBIC ≥ 6 双/单转折、bootstrap n=4000 seed=20261211、CI-only 报告）。逐器官对健康度曲线做双/单转折判定。
5. **预登记预期结果**（先写后跑）：
   - E1：健康度随年龄下降（负斜率）在多数器官成立——由炎症项驱动；
   - E2：断点不预期存在（同四门槛：双转折预计 0 席；若出现仅按探索性登记，不得升格）；
   - E3：健康度下降的分解（Δfunc vs −λ·Δinfl 贡献占比）将显示 bulk 炎症项与免疫组成漂移强耦合（这是已知组成效应的又一例，如实报告为耦合而非新发现）；
   - E4：肝的 func 项平坦（4383–4956 已登记），其健康度变化预期几乎全部来自炎症项。
6. **非年龄锚基准（并列，不混同）**：文献生理学活力锚（C57BL/6 抓力/转棒/VO2/骨密度衰退窗口）为健康度曲线形状提供非年龄基准，登记于本文件 §7；与转录组健康度并列展示、不互相换算。
7. **明确不做**：剩余寿命直线（L_max − t，零信息）；生物钟/死亡率模型训练（新项目，v2 账）。

## §7 文献生理学活力锚（C57BL/6/小鼠，直接测量）

（待文献检索后登记：锚 × 衰退起始窗口 × 出处 × 证据等级；只收直接生理测量，不用 omics 代理。）

## 产出物

- results/m3_health_score/health_score_per_sample.csv（逐样本 func/infl/health，λ=1）
- results/m3_health_score/health_verdicts.csv（17 器官 × {λ=1} 斜率/ΔBIC/CI）
- kernel 日志（run provenance）
- 论文 §5 增补一条（描述性）+ 规格表活力端点草案引用
