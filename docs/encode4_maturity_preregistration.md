# ENCODE4 成熟段实测·预注册（v1，冻结后执行）

- 冻结时间：2026-12-12；冻结 commit：本文件提交哈希；kernel 版本：v1（仅 bug 修复允许改版本，判据不改）
- 触发：M6 雷达扫查 2 命中 ENCODE4（部分）；用户裁决"按建议走"= 不修 n≥3 判据，按预注册描述性条款实测
- 等级：**描述性（descriptive）**——n=2 动物/点，动物间方差不可估；全文禁止"显著/显著差异"语言；CI 一律核级 bootstrap + 强制 n=2 注记

## 1. 数据与范围

- 数据：ENCODE4 snRNA（B6/CAST F1，Parse 组合条码），4 组织（Heart/Gastrocnemius/Cortex/Hippocampus；肾上腺出范围），7 时间点 PND4/10/14/25/36/2月/18月
- 技术通路：仅 Parse 文库（770 包，~3.5GB）；10x Multiome（PND14/2月）出范围（本预注册不使用，避免跨平台混合）
- 品系注记（强制随行）：B6/CAST F1 杂交；与 TMS（C57BL/6N）跨队列引用须注明品系差异

## 2. func 面板（冻结，不许事后增删）

- **心（12 基因）**：Myh6, Tnnt2, Tnni3, Tnnc1, Actc1, Mybpc3, Atp2a2, Ryr2, Pln, Tcap, Ldb3, Myom2
- **骨骼肌/腓肠肌（14 基因）**：Myh1, Myh2, Myh4, Acta1, Tnnt3, Tnni2, Ckm, Atp2a1, Ryr1, Casq1, Tcap, Myom2, Ldb3, Myoz1
- **脑（皮层与海马共用，16 基因）**：Syn1, Snap25, Stx1a, Syt1, Dlg4, Homer1, Grin1, Grin2a, Gria1, Gria2, Camk2a, Bdnf, Slc17a7, Gad1, Gad2, Gabra1
- 定义说明：面板 = 成体功能执行基因（收缩器/突触传递），与 M2 肝 func 面板同构（组织功能执行基因集）；不含发育标记（如 Myh7/Myh8、DCX 等）

## 3. 评分与聚合

- 逐核评分：CP10K + log1p 归一 → rank_score = 面板基因在该核全部已表达基因中的平均百分位秩（与 M2/M3 管线同构）
- 聚合层级：核 → 样本（tissue×timepoint×rep×sex 的 Parse 子库合并）→ rep 均值 → 组织×时间点均值（rep 均值的平均）
- x 轴（月）：PND4=0.133, PND10=0.333, PND14=0.467, PND25=0.833, PND36=1.2, PNM02=2.0, PNM18=18.0

## 4. 平台起点判定（冻结）

- M1 线性；M2 升-平两段：y = a + b·min(t, c)，c 候选 = 各观测时间点
- 判定：BIC(M2) − BIC(M1) ≤ −6 → 平台结构成立，报 c 的 95% CI；否则"平台起点在本数据密度下不可估"
- CI 纪律：核级 bootstrap（每样本内有放回抽核，cap 3000 核/样本）B=500；CI 宽 >0.6×跨度或贴端点 → 报"无法估计"；不报裸点估计

## 5. 跨队列合成（用户方案第一次实测装配）

- 合成定义（§2a 已裁定）：纵轴加和，合成 = 成熟度曲线 + 生理机能曲线；aging 轴展示不参与
- 定义域：**4–18 月**（成熟曲线实测域 ∩ 生理锚文献域）
- 生理锚（文献插值，点全部出自已冻结锚表）：(4月,1.0), (6月,1.0), (12月,1.0), (15月,0.97), (24月,0.80)，域内线性插值；不做锚外外推
- 归一化（冻结）：两曲线在 4–18 月域内各自 min–max → [0,1]，加和后 ×0.5（等权，display 高度减半不改变 argmax）
- 峰位 = argmax(合成)，CI 仅来自成熟曲线核级 bootstrap（生理锚视为固定常数）；掉头点由生理锚决定（文献固定值，不另估）
- 诚实注记（强制）：合成峰位 ≠ 成熟完成点；完成点在上升段末端，单独由平台起点 CI 报告

## 6. 预登记预期（E1–E4）

- E1：4 组织 func 曲线在 PND4–PND25 段显著上行（核级 bootstrap 斜率 CI 不含 0）
- E2：心/肌平台起点 CI 落在 PND10–PNM02 窗内（文献：心肌功能围产末–断奶期成熟）
- E3：脑（皮层/海马）突触面板平台起点 CI 落在 PND14–PNM02 窗内（文献：突触发生 PND7–21 密集段）
- E4：合成曲线呈"升-峰-降"单峰形状，峰位在 4–12 月带（由生理锚主导）
- E1–E4 逐条判命中/未命中，未命中如实报告

## 7. 交付物

- results/m6_radar/encode4_maturity/{func_scores.csv, plateau_onset.csv, composite.csv, composite_figure.png, kernel_log.txt}
- docs/encode4_maturity_report.md（命中明细 + 全部 n=2/品系注记）
- MANIFEST final_status 更新 + 论文 v1.5 增补段
