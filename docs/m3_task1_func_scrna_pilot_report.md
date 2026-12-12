# 任务 1 判定报告：TMS scRNA func 试点（肝，droplet/FACS 分平台）

- 判据冻结：docs/m3_task_order.md 裁决 2【plato 修正版】+ docs/m2_method_registration.md §3.2（同构口径，max）——冻结 commit cb33187，早于本试点任何结果查看。
- 执行：Kaggle kernel williamhlq/plato-m2-func-scrna-pilot v9（COMPLETE，2026-12-12）；数据 = figshare 官方 processed 肝 h5ad（droplet 308MB / facs 134MB）+ S3 full-metadata.csv 权威标签 join；肝细胞伪批量（每动物 ≥100 细胞）+ singscore 型秩评分（plato_assets，func 43/44 命中、aging 276/300 命中）。
- 产出：results/m2_func_scrna_pilot/（评分表、LOO 表、判定表、方向 sanity、逐动物肝细胞数、组成表、结构诊断全记录）。

## 一、判定（逐平台三行表）

**droplet**（肝细胞 2929/7294；7/12 只动物 ≥100 肝细胞；LOO 可算年龄组：仅 3m）：
- Δ判据：func δ_noise = 114.74（3m，n=3 LOO 均值 SD 跨年龄最大值）vs δ_bio = 4.95 → **不过线（23.2×）**；aging δ_noise 165.48 vs 107.27 → 不过线。
- 判据备注：δ_bio = 10% × span(1m→21m) = 4.95——末龄锚点退化为 21m 单只雌鼠；24m 两雄（74/4 个肝细胞）与 30m（1/29 个，第三只 0 个）全部 <100 被剔除，**30m 无达标动物**。
- 结论：`fail_noisy`——即使只看唯一可算年龄组，func 池化层 LOO 噪声远超 δ_bio。

**FACS**（2859 细胞；4/9 只动物 ≥100 肝细胞：18m 1 雄、24m 2 雄、3m 1 雌；次达标 18_45_M 94 个贴线出局）：
- Δ判据：无任何年龄组 n≥3 → LOO 结构性不可算（δ_noise = NA vs δ_bio = 181.67）。
- 结论：`inestimable_no_ages`——结构上不可判。

**方向 sanity（两平台全过，描述性）**：func ρ<0（droplet −0.131 / facs −0.316）；aging ρ>0（droplet 0.767 p=0.044 / facs 0.949）。

## 二、任务 1 总判定：**No-Go——func 层语义关闭，图谱定格 bulk-only**

按裁决 2 预注册分支："不过线记录'不可判'并接受 bulk-only 语义"。两平台合并结论：
1. droplet：唯一可算年龄组上噪声 23× 超线——真阴性（非结构性）；
2. FACS：LOO 结构性不可判；
3. 6–15 月单细胞空档（M1 定论）使 func 双转折在单细胞层本就无锚点。

**附带描述性观察（不进推断，供 M3 语义背景）**：droplet 肝细胞池化 func 评分在 1→21m 几乎平坦（4383–4956），而 M2 bulk func 随年龄大幅下降——bulk func 的年龄信号与 18.6× 噪声主要来自细胞组成变化而非肝细胞内在功能下降，与裁决 2 的组成效应假设方向一致。

## 三、数据 Quirk 偏差记录（figshare 官方 processed h5ad，旧格式）

1. obs 为复合 Dataset，全部字段可读；但官方 annotations 对象的 `cell_ontology_class`/`louvain`/`leiden` 均为簇号（非类型名），`age`/`sex`/`mouse.id` 字段值损坏（如 18m 鼠标 age='2'）——**标签一律以 S3 full-metadata.csv join 为权威**（droplet 按 `cell` 列精确匹配 1.0000；与文件内损坏字段交叉核对记录在案）。
2. full-metadata.csv 的 `cell` 列对 FACS 行全为 NaN——FACS 权威条码在 `index` 列，且基因组注释后缀与 h5ad 不同（meta `.mm10-plus-0-0-1` vs h5ad `.mm10-plus-4-0`），须去后缀按 `Well_Plate_Plate_S` 前缀匹配。
3. droplet 30m 第三只雄鼠在肝 h5ad 中肝细胞数为 0（S3 元数据计 3 只 30m 雄）——老年 droplet 肝细胞捕获坍缩（1–29/只），为组成效应的直接证据，记入 M3 语义背景。

## 四、对 M3/M6 的影响

- M3：aging 轴主线不受影响（bulk 承担）；func 层不再出现在 M3 交付物（预注册 §1 已冻结"M3 不做 func 标志跑批"）。
- M6：任务 3 三候选已核实完毕（①②不达标、③端点校验入 MANIFEST，commit 36fcdcf）——**func 第二单细胞源不存在**，bulk-only 语义为终局；新 bulk 数据救不了 func 层（任务书既定）。
