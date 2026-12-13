# 文献锚定功能平台区间（第一代）——肝示范 + 脑对照

日期：2026-12-12。状态：交付（P2）。依据：docs/plan_amendment_v2.md §1 研究问题 v2 之第二问（"现有知识能给出的最短区间是什么？"）与 §5 P2。

## 1. 原则

- **只用生理学直接功能测量**（酶活性、血浆蛋白浓度、行为/感知功能），**不用 omics 代理**。mRNA 表达数据仅在无活性测量时以低等级引用并明标"表达≠活性"。
- 本表与 M3/M5 转录组 func 结果**并列报告、不混同**：文献区间回答"现有知识能给出的最短区间"；转录组 func 维度维持"在公共数据 + 锁定判据下不可判"的 bulk-only 终局措辞。
- 证据等级：**A** = 纵向个体内测量或大样本 normative 数据；**B** = 横断面多年龄点（死后肝微体 / 临床抽血）；**C** = 综述二手引用。
- 达峰区间统一报告为"**达成人（platform）水平的年龄窗口**"，即文献支持的最短与最长锚点；多数端点为横断面，窗口是采样密度决定的，不等于转折点本身。

## 2. 肝（示范组织）：物种 × 功能端点 × 达峰区间

| 物种 | 功能端点 | 测量类型 | 达峰/达成人区间 | 证据等级 | 出处 |
|---|---|---|---|---|---|
| 小鼠 | CYP 药物代谢活性（睾酮羟化酶、芳香酶） | 肝微粒体酶活性 | **PND 15–25** 达成鼠样水平 | B | 肝脏微核幼龄小鼠综述（引活性测定）[1] |
| 小鼠 | Cyp3a11/13/25 mRNA（低等级，表达≠活性） | qPCR/时间序列 | 出生后上升，**day 15–20 至稳态** | B（明标表达代理） | Hart et al. 2009, DMD 37:116–121 [2] |
| 小鼠 | 血清白蛋白 | 血浆蛋白浓度 | **~PND 21–35（4 周）** 达成人水平 | B | JAALAS 2009 常用啮齿类血清蛋白参考值 [3] |
| 人 | CYP3A4 活性（睾酮 6β-羟化） | 死后肝微体活性 | 胎儿极低 → 3 月–1 岁达成人 30–40% → **~1–2 岁达成人** | B | Lacroix et al. 1997（经 de Wildt 2002 综述引述）[4] |
| 人 | CYP2C9 | 肝微体（表达+活性） | 出生→成人**线性渐进成熟**，无锐利平台 | B | Pediatric Research 2017（CYP/FMO 年龄依赖）[5] |
| 人 | 血清白蛋白 | 血浆蛋白浓度 | 出生即 75–80% 成人，**渐进达成人（~1 岁内）** | B | McNamara，蛋白结合预测（PubMed 12049488）[6] |
| 人 | 凝血因子 | 血浆因子水平 normative | FV/FXIII 生后 **5 天**；维生素 K 依赖因子（FII/VII/IX/X）**~6 月** 达成人范围；接触因子更晚 | A/B | Andrew et al. normative 数据（经 McGill 发育止血综述引述）[7] |

**综合（小鼠肝）**：多端点窗口 **PND 15–35 ≈ 0.5–1.2 月**。与 M3 判别器协变量表 COV_A 的 liver = 1.0 月**一致**（commit 2578ed1）。

**综合（人肝）**：端点异质，窗口 **~0.25–2 岁**——凝血最快（0.25–0.5 岁）、白蛋白居中（渐进）、CYP3A4 最慢（1–2 岁）、CYP2C9 无锐利平台。人侧"成熟完成点"不是单点而是端点谱，这本身写入结案措辞。

## 3. 脑（对照组织，第二个、最后一个组织）：物种 × 功能端点 × 达峰区间

| 物种 | 功能端点 | 测量类型 | 达峰/达成人区间 | 证据等级 | 出处 |
|---|---|---|---|---|---|
| 小鼠 | 空间视力（视动反应光栅敏锐度） | optomotor 行为（个体内纵向） | P15 睁眼 0.031 cyc/deg → **P24 达峰 ~0.4 cyc/deg**；环境丰富化组 P31 | A | Prusky et al. 2004, IOVS（virtual optomotor）[8]；Sale et al. 2007 [9] |
| 人 | 视锐度（optotype/光栅） | 临床视力测量 | **3–6 岁** 达成人值 | B | Maurer 综述（引纵向临床序列）[10] |

**综合（小鼠脑）**：视觉功能 **~PND 24–31 ≈ 1 月**。注意：COV_A 的 brain = 3.0 月取的是更保守的突触/高级功能成熟时间线；脑功能成熟**端点异质**（初级感知功能早、突触可塑性窗口与高级功能晚），如实在此注明，COV_A 取序值偏保守侧。

**综合（人脑）**：视锐度 **3–6 岁**；人侧无对应公共数据的发育期锚点，与 M4 结论（GTEx 无 <20 岁锚点、成熟点 by design 不可估）互相印证。

## 4. 物种换算观察（并列报告，不换算主张）

- 小鼠肝 0.5–1.2 月 / 小鼠寿命 ~2.5–3 年 ↔ 人肝 0.25–2 岁 / 人寿命 ~80 年：按寿命比例换算小鼠 1 月 ≈ 人 ~2–3 岁，两物种窗口在比例尺度上**相容**；按"发育事件锚定"换算（断奶/性成熟）亦可对齐。本表只并列观察，**不做换算主张**（v2 已取消物种换算条款）。

## 5. 与第一问/第三问的衔接

- 本表是**第一代区间**：由现有知识直接给出，独立于公共数据判定能力。它不改变第一问的答案（公共数据 + 锁定判据下不可定位），也不被其削弱。
- 交 P3 条件映射（α 不可辨识，映射为条件性量化）与 P4 规格表（未来实验双标志设计以钉死 α，将条件区间收敛为真区间；本表区间作为**旁证基准**写入规格表）。

## 7. 锚点裁决（2026-12-12 用户指令）：单一"成熟完成点"取哪个定义？

> 本节取代 §2/§3 综合行的"端点谱并列"读法：按用户裁决，不把各功能 a/b/c… 各自成熟时间并列成区间，而是裁决单一锚点定义，把区间重新收敛为**一个点**。

### 7.1 两种候选定义（多方查证）

| 定义 | 小鼠数值 | 人数值 | 证据 |
|---|---|---|---|
| **口径 1：性成熟为标志** | 阴道开启 P29.1±2.4、首情 P41±2、包皮分离 P36.5±1.1；围青春期窗 28–40 d（雌）/30–40 d（雄）→ **P28–42 ≈ 0.9–1.4 月** | 男 Tanner V ~16–18 岁、女 ~14–16 岁；骨骼龄 17 岁普遍完成 → **~14–18 岁** | Endocrinology 2018 综述 [11]；Deboer & Li 2011（经 PubMed 27590721 引述）[12]；青春期临床综述 [13] |
| **口径 2：最后功能成熟时点** | 前额叶回路在青春期经历小胶质介导分解与重接线，成年样模式与认知成熟于青春期后达成（成像纵贯）→ 末端 ≈ 青春期末 **~P60 ≈ 2 月** | 执行功能规范轨迹（多数据集联合）18–20 岁达成人水平（结构成熟口径 ~25 岁）→ **18–20 岁** | Neuron 2023（小鼠 PFC 青春期重构为认知成熟所需）[14]；Nat Commun 2023 规范轨迹 [15] |

### 7.2 裁决：口径 2 最正确

1. **逻辑一致性**：复合 func 评分/衰老轴在任一成分仍在上升时不可能平坦——"平台起点"在数学上就是各端点成熟时点的上确界 max(端点)。口径 1 给出的性成熟点早于末端功能成熟，用它当"完成点"会把仍在上行的尾迹并入平台，定义上自相矛盾。
2. **实证判别**：两口径的偏离集中在脑——小鼠性成熟 P28–42 vs 前额叶青春期后重接线至 ~P60（差 ~3 周）；人性成熟 14–18 岁 vs 执行功能 18–20 岁成熟（差 2–7 岁）。肝/视觉等早熟端点两口径本来就重合，分歧完全由"最后成熟的功能"决定——恰是口径 2 的定义域。
3. **与本 project 数据自洽**：小鼠肝减速点 CI [4.5, 16.5] 月 > 2 月完成点（平台先于可测减速，序关系成立）；COV_A brain = 3.0 月与 P60 = 2 月同量级；规格表首年龄点 2 月恰落在完成点上（设计无需改动）。
4. **口径 1 的保留价值**：作为跨物种同源、测量精确的**下界锚**与寿命比例换算的事件锚（计划 §五"发育事件锚定"），不上位为完成点。

### 7.3 重新锚定的第一代"点"（三层结构，2026-12-12 用户确认）

- **完成点（主定义）**：最后功能成熟时点——**小鼠 ≈ 2 月**、**人 ≈ 18–20 岁**。这是"那个点"的唯一答案。
- **保守带（区间概念的承载）**：完成点的不确定性带宽——小鼠 **[1.4, 2] 月**、人 **[18, 25] 岁**（上端来自结构成熟口径，下端来自端点窗口与品系变异）。旧"端点谱多区间"读法废除，全部残余不确定性收进保守带。
- **性成熟（标志点，非完成点）**：可精确测量、跨物种同源的里程碑——小鼠 0.9–1.4 月、人 14–18 岁。**只作下界锚**（位于完成点之前），引用时必须标注"里程碑/下界"；在所有已查证场景中早于完成点（偏离集中于脑），不得顶替完成点作为论文定义，否则审稿必问"两个点哪个是定义"。
- 推论（诚实注记）：人 GTEx 轴起点 24.5 岁的 20–29 bin 可能含 18–25 岁成熟尾迹——不推翻 M4 近线性结论，但在 M4 报告措辞中如实带一句"最年轻 bin 可能残留成熟贡献"。
- 前提声明：完成点的"最后功能"依赖预注册端点集（本表 §2/§3 已注册的端点 + 前额叶/执行功能）；未注册的更晚端点不在定义域内，否则定义本身不可判定。
- **区间的最终定性（2026-12-12）**：端点谱/第一代区间是研究过程的中间产物，使命已完成——降格为两用途：①保守带 = 完成点的误差表达（随端点集扩充与未来双标志数据更新收窄，点无带即过度声称）；②**性成熟点 → 完成点的间隔本身是可检验观察量**（小鼠 ~3 周、人 ~2–7 岁），度量"青春期后成熟尾迹长度"即脑可塑期窗口，可进论文作小结论。

### 7.4 新增出处

11. Comparing postnatal development of gonadal hormones and associated social behaviors in rats, mice, and humans. Endocrinology. 2018;159(7):2596（围青春期窗表）。
12. Does puberty mark a transition in sensitive periods for plasticity in the associative neocortex?（PubMed 27590721；阴道开启/首情/包皮分离数值）。
13. Normal pubertal development: clinical aspects（Tanner 时点、青春期完成 16–18 岁）。
14. Reorganization of adolescent prefrontal cortex circuitry is required for mouse cognitive maturation. Neuron. 2024;112(3):421-440.e7（doi:10.1016/j.neuron.2023.10.024；2023-11-17 在线发表；PII S0896-6273(23)00805-X）。
15. A canonical trajectory of executive function maturation from adolescence to adulthood. Nat Commun. 2023（s41467-023-42540-8；18–20 岁达成人水平）。

## 8. 出处清单

（§1–§5 与 §7 共用；11–15 为 §7 新增）

1. Effectiveness of the liver micronucleus assay using juvenile mice（PMC5559381）——小鼠 CYP 活性 PND15–25 与 mRNA PND20–30 引述。
2. Hart SN, Cui Y, Klaassen CD, Zhong XB. Three patterns of cytochrome P450 gene expression during liver maturation in mice. Drug Metab Dispos. 2009;37:116–121.
3. Reference values for serum proteins of common laboratory rodent strains. J Am Assoc Lab Anim Sci. 2009（PMC2715929）——小鼠白蛋白 4 周达成人水平。
4. Lacroix D et al. 1997（人类肝微体 CYP3A4 个体发生；经 de Wildt SN, Cytochrome P450 3A: ontogeny and drug disposition 综述引述）。
5. Cytochrome P450 and FMO families: age-dependent differences in expression and functional activity. Pediatr Res. 2017（pr2017226）——CYP2C9 线性成熟。
6. Protein binding predictions in infants（PubMed 12049488）——人血清白蛋白出生 75–80%。
7. Principles of hemostasis in children: models and maturation（McGill 综述，引 Andrew et al. normative 数据）——维生素 K 依赖因子 ~6 月。
8. Prusky GT et al. Rapid quantification of adult and developing mouse spatial vision using a virtual optomotor system. Invest Ophthalmol Vis Sci. 2004.
9. Sale A et al. Acceleration of visual system development by environmental enrichment.（EC 小鼠 P31 达成人水平）
10. Maurer D. Visual acuity: the role of visual input in inducing postnatal change.（成人值 4–6 岁；另 Arch Dis Child 报告 3 岁确认）
