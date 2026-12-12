# M2 肝方法学试点报告（Go/No-Go 判定）

日期：2026-12-12
依据：maturity_plateau_atlas_plan.md §五/§七 M2、docs/m2_method_registration.md（冻结版判据）、docs/m1_split_lock.md、axis2 framework_spec.md。
执行：plateau 模块（本仓库）+ Kaggle kernel plato-m2-liver-bulk（v1–v6，终版 v6 COMPLETE）+ utility kernel plato-plateau-assets v1；本地出图与单转折敏感性（plot_liver.py，plateau 同一实现）。

---

## 1. 执行摘要与判定

**判定：按计划 §七预注册收窄分支——双转折点（成熟完成点 + 衰老起点）管线在 bulk 层 No-Go；收窄为"衰老轴单转折点（斜率变化）图谱"，论文主张相应降级。**

- 功能标志（44 基因 CYP450/代谢集）评分轨迹在 GSE132040 肝 bulk 上**噪声主导、无三段结构**：LOO 噪声 δ_noise(max)=2292 ≫ δ_bio=123（雄）；三段 vs 线性 ΔBIC=-2.2（雄）/−3.2（雌），均不支持任何分段结构。这是 axis2 func 轴 δ_noise>δ_bio 教训在 bulk 层的复现——判据、数据、结论都与 framework_spec QC-1 类比一致。
- 衰老轴（aging_high/low 各 300 基因）**信号干净**：方向 ✓（Spearman ρ=0.94 雄 / 0.85 雌，均 p<1e-4）；LOO 噪声 274 < δ_bio=388（雄，通过）；雄性**单转折点成立**（ΔBIC=8.6>6，拐点 ≈6 月，斜率 298.5→118.1，HPD [4.5,13.5]）——衰老轴上升在此减速。
- 雌性（n=2/年龄点）LOO 噪声不可计算、单转折不成立（ΔBIC=-0.1）——性别分层推断在 bulk 仅雄性可行（M1 已预判）。

## 2. 数据与实现

- 数据：GSE132040 肝 bulk，55 库（雄 10 年龄点 39 库，其中 24m 缺 1 只；雌 8 点 16 库，缺 24/27m）——与 MANIFEST 核实口径一致。计数 54,357 基因 × 55 样本（gencode.vM19）。
- 评分：CP10K+log1p → singscore 型列内秩评分（dualaxis.scoring 逐位移植；检测数<5 计 0 口径）。基因集覆盖 42/44 functional、300/300 aging_high/low（缺失 2 个 func 基因，低影响）。
- 转折点估计：plateau 模块（hinge OLS + bootstrap 4000/seed 20261211 + 网格后验 HPD），判据全部按 docs/m2_method_registration.md 冻结值执行。
- 文件指纹：counts.csv.gz = 40,106,215 bytes、meta.csv.gz = 17,294 bytes（sha256 未在 kernel 端采集，M3 起补采）。

## 3. 结果明细

### 3.1 方向 sanity（表 results/m2_liver_bulk/direction_sanity.csv）

| sex | score | ρ | p | 预期 | 判定 |
|---|---|---|---|---|---|
| M | aging | +0.943 | 3.2e-19 | up | ✓ |
| F | aging | +0.846 | 3.6e-05 | up | ✓ |
| M | func | +0.212 | 0.195 | down | ✗（无净下降） |
| F | func | +0.509 | 0.044 | down | ✗（净上升） |

func"期望下降"判据在 bulk 上**误设**（见偏差 #10）：轨迹实为围绕 ~12,000 振荡（1m 均分 12,806 → 6m 10,986 → 12m 14,300 → 18m 10,177 → 27m 14,041），无单调趋势。评分实现本身经 aging 轴交叉验证无实现错误。

### 3.2 LOO 噪声 vs δ_bio（表 loo_noise_vs_delta_bio.csv）

| sex | score | δ_noise max | δ_bio(10%净跨度) | 判定 |
|---|---|---|---|---|
| M | func | 2291.8 | 123.5 | **✗（18.6×）** |
| M | aging | 274.3 | 388.0 | ✓ |
| F | 两者 | 不可计算（n=2/年龄点，jackknife 需 ≥3） | — | 不可判（CSV 中 False 系 NaN 比较产物，按"不可判"解读） |

稳健性：func 的 δ_bio 若改用逐年龄均分全距（max−min=4123→δ_bio=412）替代净跨度，噪声仍超标 5.6×——判定对 δ_bio 定义不敏感。

### 3.3 转折点判定（表 liver_breakpoint_verdicts.csv + 本地单转折敏感性）

三段（双转折，平台结构）判据下**全部 monotonic**（ΔBIC：M/func -2.2、F/func -3.2、M/aging 5.2、F/aging 1.9，均 <6）。**不报告任何转折点 CI**（冻结规则：平台结构不支持即无 CI 可报；HPD 输出仅在平台成立时有意义）。

收窄路线（n_breaks=1，预注册于方法登记 §3.3 的单转折分支）：

| sex | score | ΔBIC vs 线性 | 拐点 | 段斜率 | 1-break HPD 95% | 判定 |
|---|---|---|---|---|---|---|
| M | aging | **8.6** | ≈6.0 月 | 298.5 → 118.1 | [4.5, 13.5] | **成立（衰老轴上升减速点）** |
| F | aging | -0.1 | — | — | [4.5,16.5]（平坦后验） | 不成立（n=2 功效不足） |
| M | func | -1.4 | — | — | — | 不成立 |
| F | func | -1.9 | — | — | — | 不成立 |

图：results/m2_liver_bulk/liver_bulk_trajectories.png（四面板：逐年龄均分±SD + 1-break 拟合）。

### 3.4 概念对齐（重要）

M 雄性 aging 轴拐点 ≈6 月是**衰老轴上升的减速点**（aging score 始终上升，1m 起已在升）——**不是**计划主定义的"衰老起点"（=功能标志第二段斜率转负）。功能标志定义的衰老起点与成熟完成点在 bulk 层均不可估。若 M3 维持此路线，图谱的语义是"衰老速度变化点（aging-axis slope-change）"而非"平台区间"——论文主张需按此降级改写。

## 4. Go/No-Go 判据逐步判定（方法登记 §3）

1. 方向 sanity：aging ✓ / func ✗（判据误设，见 #10）→ 部分通过。
2. 噪声门槛（雄 func）：**FAIL** → 双转折管线 No-Go。
3. 转折点可判性：func 两侧均不可判；aging 轴雄性单转折可判（ΔBIC 8.6，HPD 宽 9 个月 ≈ 35% 年龄跨度，在冻结的 CI 宽度门槛内）。

综合：**触发计划 §七预注册收窄分支**——"功能标志评分信噪比不足以支撑转折点估计 → 收窄为单转折点图谱，论文主张相应降级"。收窄路线的承载轴为 aging 轴（雄性 bulk），非 func 标志。

## 5. 对 M3 的修改设计（按收窄分支）

1. **M3 主图谱**：17 器官 bulk × aging 轴 × 单转折点（n_breaks=1）估计，雄性为主推断（雌 n=2 仅描述）；输出拐点 CI + ΔBIC + HPD 一致性。逐器官先报"成立/不成立"（ΔBIC>6），再报 CI。
2. **func 标志层**：bulk 判"不可判"照计划 §三标注，不插值。func 标志的双转折语义转到单细胞侧（droplet 6 组/FACS 池化）作描述性层，推断门槛"每组 ≥3 只"照 M1 纪律执行——预期多数组不可判。
3. **增速图谱增值项**：1-break 拐点前后斜率比（衰老加速度）作为每器官第二列指标——M 雄肝为 298.5/118.1 ≈ 2.5×。
4. M6 增援登记：func 标志噪声对策（更大基因集/伪批量池化/代谢辅助评分）在 bulk 层已被 v6 证伪一次；增援优先级下调，单细胞池化层先行。

## 6. 偏差记录（续 M1 报告 §9 编号）

| # | 事项 | 处理 |
|---|---|---|
| 9 | 本机到 www.googleapis.com（Kaggle CLI blob 上传通道）不可达，`kaggle datasets create` 三次挂死 | 改走 utility kernel 路线：plateau 模块+基因集打包为单文件 plato_assets.py（gen_assets.py 生成），kernels push 通道（api.kaggle.com，M1 已验证）发布；probe kernel 查明 kernel_sources 挂载路径 /kaggle/input/notebooks/<user>/<slug>/__script__.py（文件名为 __script__.py，需 importlib 显式加载） |
| 10 | 方法登记 §3.1 的 func 方向判据（"期望随年龄下降"）在 bulk 层误设：肝功能标志轨迹实为无净趋势振荡，1m 幼龄端并不低于老年端 | 按冻结流程如实记录 FAIL 并排查：实现经 aging 轴验证无误，误设的是预期方向本身；M3 若在单细胞层重试 func 方向判据，须先按发育生物学重写预期（成熟期上升→老年期下降的形状，而非单调下降） |
| 11 | 雌性 LOO 噪声 CSV 中 noise_lt_bio=False 系 n=2/年龄点 jackknife 不可计算后的 NaN 比较产物 | 报告一律按"不可判"解读，不作为 FAIL 引用；kernel 输出表保留原样 |
| 12 | GSE132040 雄 24m 肝仅 3 只（MANIFEST 已登记"标称 952 缺 5"在肝层的落点）；method registration 的 δ_noise jackknife 对 n=3 仍可算（LOO 3 个均值） | 不影响判定；M3 逐器官需登记各年龄点实际重复数 |

## 7. 交付物清单

| 文件 | 说明 |
|---|---|
| plateau/*.py + tests/test_plateau.py | 模块与 9/9 单元测试（5270822 入库） |
| notebooks/m2_assets_kernel/ | plato_assets 单文件资产 + 生成链 + kernel 元数据 |
| notebooks/m2_liver_bulk/ | M2 kernel 脚本（v6 终版）+ 出图脚本 |
| results/m2_liver_bulk/ | kernel v6 五张输出表 + 运行日志 + 轨迹图 |
| docs/m2_method_registration.md | 冻结判据（commit 9ddf446，先于结果） |
| MANIFEST.csv | GTEx 分布核实 + adt8307 accession 核实更新 |
| 本报告 | Go/No-Go 判定 + 偏差 #9–#12 + M3 修改设计 |

## 8. 验证集回放影响

收窄决定改变了 M3/M4 发现集分析形态，按 split_lock §3.1，验证集（GSE132901/TS v2）仍保持未打开状态；预注册预测 P1（衰老轴方向）与收窄路线兼容——回放仍按方法登记 §5 执行，无需修改锁定文档。
