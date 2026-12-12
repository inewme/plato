# M1 数据盘点报告（成熟平台图谱）

日期：2026-12-11
依据：maturity_plateau_atlas_plan.md §四/§七 M1；axis2 docs/framework_spec.md（QC 门槛对齐）、novelty_report.md（定位）、stage3_report.md §6（报告范式）。
执行环境：本地（仅网页核实 + 小表整理，未读任何原始矩阵，未写分析代码）。
状态：**盘点完成，门槛待用户书面确认**（见 §8）。

---

## 1. 执行摘要

- 小鼠侧主参考确认为 **TMS = MACA（同一数据集，GSE132042）**：NIA 官方新闻明确 "The Tabula Muris Senis or 'Mouse Aging Cell Atlas'"。计划中"TMS/MACA 1–30 月龄单细胞"由 droplet（6 年龄组）+ FACS（10 年龄组）两部分构成，**二者年龄覆盖互补**——droplet 缺 6–15 月龄，FACS 补上。
- 配套 bulk = **GSE132040（17 器官 × 10 年龄点）**：雄 n=4 × 10 点、雌 n=2 × 8 点（雌缺 24/27 月），Schaum 原文逐条核实。
- **关键设计事实（对图谱可行性有直接影响，kernel v8/v9 定稿）**：
  1. TMS 单细胞 = droplet（6 年龄组，23 只 processed）+ FACS（**仅 3/18/21/24 月 4 组，21 只**）；**两者同缺 6–15 月龄，单细胞侧平台段无覆盖**。
  2. bulk（17 器官 × 10 年龄点，雄 n=4/点）是唯一密集年龄序列 → 图谱推断主力在 bulk 层，单细胞作细胞类型分解辅助。
  3. bulk 雌性缺 24/27 月 → 性别分层衰老端估计在雄性更强。
  4. 人类侧 GTEx 无 <20 岁数据 → 人类成熟完成点（约 20–30 岁）仅贴边覆盖，CI 必宽或无法估计；人类侧重心按计划落在衰老起点（~50 岁拐点）。
- 发现/验证集划分已形成书面提案（§7），**待用户批准后锁定**；锁定前验证集数据不打开。

## 2. 核实方法

逐条网页核实（GEO Series 页、Nature/PMC 原文、figshare、GTEx portal/NIH、NIA 新闻、HCA/HCATA 页面），axis2 已由 Kaggle kernel v6（2026-12-10）核实的条目直接复用并标注来源。核实日期 2026-12-11；凭记忆一律标"未核实"。核实记录见 MANIFEST.csv 各行 verification_status 列。

**增补（2026-12-12，仲裁教训 #13）——归属核查三步法**：任何数据集归属/组成判断，入库前依次执行——① 先查 Series_relation（Super/SubSeries 结构，如 GSE132042=SuperSeries 继承 GSE132040 bulk 的 947 样本）；② 再核对 characteristics 原文字段（不凭平台/库信息推断 method 标签）；③ 最后用"样本数 vs 动物数"算术互斥做归属 sanity check（如 932 个 SS2 文库需 ≥41 只小鼠，与官方 21 只矛盾即证伪）。与轴方向 sanity 并列为核查前置项。

## 3. 小鼠侧盘点（详见 MANIFEST.csv 前 4 行）

| 数据集 | 角色 | 年龄点 | 重复/性别 | 细胞数/样本 | 文件大小 | 核实状态 |
|---|---|---|---|---|---|---|
| GSE132042 droplet | 主参考 | 1/3/18/21/24/30 月（6 组） | 19 雄 + 11 雌 / 全 6 组；逐年龄×性别×组织拆分未核实 | 每库 ~1–6k（未核实）；全集 >352k cells | figshare h5ad 7.68 GB | verified（web） |
| GSE132042 FACS SS2 | 主参考 | 1/3/6/9/12/15/18/21/24/27 月（10 组，逐组织略有差异） | 每组织×年龄 雄 4 + 雌 2，部分 24/27 月雌缺（axis2 kernel v6） | 每动物×cell-type 数十–数百；FACS 全集 110,096 cells | figshare h5ad 4.47 GB | verified（axis2 kernel + eLife） |
| GSE132040 bulk | 主参考 | 1–27 月 10 点 × 17 器官 | 雄 4/点 ×10；雌 2/点 ×8（缺 24/27）；947 库 | NA（bulk） | 未核实 | verified（web，原文） |
| GSE132901 Calico | 验证候选 | 7–8 月 vs 22–23 月（2 点，仅雄） | 肾/肺/脾各 4 young + 3 old；每动物 2 技术重复 | RAW.tar 201.9 MB | verified（web） |

人等效年龄映射（Schaum 原文核实）：1m=13 岁、3m=20、6m=30、9m=36、12m=43、15m=50、18m=56、21m=63、24m=69、27m=75。

## 4. 人类侧盘点（MANIFEST 后 4 行）

| 数据集 | 角色 | 年龄覆盖 | 规模 | 核实状态 |
|---|---|---|---|---|
| GTEx v8 | 主参考 | 20–79 岁 6 bins，49–54 组织位点 | 838 donors（557M/281F）/ 948 RNA donors / 17,382 样本 | verified（web；逐组织×bin 分布未核实） |
| Science adt8307 海马（Ren lab） | 主参考（~50 拐点复核） | 成年全程 | 样本数/性别分层/accession **未核实** | verified_paper_only |
| Tabula Sapiens v2 | 辅助 | 24 donors，22–74 岁 | ~1.1M cells | verified（web） |
| HCATA | 辅助（检索地图） | 0–103 岁，>50 组织，76 文献聚合 | 92M cells / 3,475 samples | verified（web） |

## 5. 年龄空档分析（data/slim/m1_gap_matrix.csv）

- **肝**：发育端 GSE209749 至 P60，与衰老端 1m 无空档——唯一"无缝"组织，且 axis2 已有 CYP450 功能基因集与评分管线，M2 试点首选维持不变。
- **心/肌/胰/eWAT/视网膜**：发育端 P28–P56 或有桥接，与 1m/3m 衔接良好或重叠。
- **脑皮层（P4 → 1m，空档 0.87 月）与皮肤（P0 → 1m）**：空档最深；神经元/表皮成熟完成点很可能落在空档内 → 按预注册规则直接预备"无法估计"标注，M6 检索青春期序列补点（HCATA/GEO 为检索入口）。
- **bulk 侧**：无专属发育段（1m 起），成熟完成点一律标"无法估计"；bulk 只承担衰老起点估计与人类 ~50 岁拐点。
- 断奶–性成熟段（P21–P56）全局结论：主参考内锚点 = 1m、3m（FACS+bulk）+ 部分组织的发育端延伸（肌 2 月、eWAT 1.25 月）；平台左端点估计精度由这些锚点决定，置信区间预期宽。

## 6. 对 QC 门槛与管线的预判（对齐 framework_spec）

1. **QC-2（≥100 细胞/伪样本）**：FACS Smart-seq2 的大量动物×cell-type 组将低于 100 细胞 → 按规则池化或排除；盘点点位：FACS 伪样本池化率需在 M2 用肝先行实测。
2. **评分与批校正**：droplet 与 FACS 平台、bulk 独立 → 计划 §五.4 跨数据集校准为必做项；singscore 型秩统计的跨数据集仅比方向（framework_spec §2.3），转折点估计在单一数据集内做、另一平台作敏感性。
3. **QC-1 类比（噪声 vs 信号）**：axis2 三臂实测 func 标志 δ_noise > δ_bio 的教训提示 M2 Go/No-Go 判据应为"功能标志评分在 TMS 肝 bulk+FACS 年龄序列上的轨迹信噪比"，与 δ_bio=10% 跨度约定对齐。
4. **组成效应**：TMS 的组成漂移是文献已证实的现象（Schaum：脂肪免疫浸润；TMS 原文：细胞比例随年龄变化）→ 计划 §五.3 显式建模维持不变。

## 7. 发现/验证集划分（**已按用户裁决 1 书面锁定**，见 docs/m1_split_lock.md）

- **发现集**：GSE132042（droplet+FACS）+ GSE132040（bulk）+ GTEx v8 + Science adt8307（后者为有条件席位：M2 期间核实数据条款允许再分发衍生统计量，不达标则移除并由 HCATA 遴选候选顶替）。
- **验证集（一次性回放，不回调）**：
  - GSE132901（Calico，肾/肺/脾，7–8 vs 22–23 月，仅雄）：预注册预测 P1–P3 已登记（复现衰老侧方向信号；不承载成熟完成点估计；技术重复按动物合并）。
  - Tabula Sapiens v2：预注册为**仅描述性回放**（change-point 预期"不可判"，为预期内结局，不参与通过/失败判定）。
  - HCATA 遴选第三验证集：有条件席位，默认空缺；核对不过降级为描述性参考，不凑数。
- 预注册数值判据（CI 重叠规则等）在 M2 方法登记定稿时书面化，早于任何验证集回放。

## 8. 门槛判定

M1 门槛 = "两侧年龄序列数据集清单核对完成（重复数、年龄点、性别分层、每样本细胞数）+ 发现/验证集划分书面锁定"。

- 清单核对：核心事实已核实（年龄点、重复数、性别设计、文件大小、细胞规模）；遗留 3 项按用户裁决 2 的顺序执行：
  1. **第 1 项（TMS droplet 逐年龄×性别×组织动物数）最先**——它卡 M2：每组 <3 只的年龄点不进推断；肝覆盖达标即启动 M2，不等其余两项。执行结果见 data/slim/tms_animals_by_tissue_age_sex.csv 与 §8.1。
  2. 第 2 项（adt8307 accession 与数据条款，重点：允许再分发衍生统计量）与第 3 项（GTEx 逐组织×bin 分布）在 M2 试点运行期间并行。
- 划分锁定：**已锁定**（docs/m1_split_lock.md，v1，2026-12-11，含预注册预测与不回调条款）。

### 8.1 第 1 项核实结果（kernel v8/v9 定稿，三源交叉一致）

| 层 | 年龄组 | 动物数（processed） | 肝覆盖 |
|---|---|---|---|
| droplet | 1/3/18/21/24/30 月（6 组） | 23 只（原始 30，QC 后 23；Lab Animal 评论口径） | 12 只 / 6 年龄组 / 7,294 细胞 |
| FACS SS2 | **3/18/21/24 月（4 组，非 10 组）** | 21 只（3m 5M+5F，18m 2M+2F，21m 3F，24m 4M） | 9 只 / 3 年龄组 |
| bulk GSE132040 | 1–27 月（10 组） | 雄 4/点 ×10 + 雌 2/点 ×8 | 达推断标准（雄每组 4） |

核实路径：S3 官方 FACS 元数据 CSV、figshare 官方合并 h5ad（新格式 codes 与官方 CSV 完全对齐）、eLife 62293 正文——三源一致。**结论：TMS 单细胞侧无任何组织覆盖 6–15 月龄**（droplet 与 FACS 同缺），计划"单细胞主图谱 + FACS 补平台段"假设不成立；**bulk（10 年龄点）是唯一密集年龄序列**。肝 FACS 每 动物×cell-type 中位数 ~13 细胞、90.3% 组 <100 细胞（QC-2 池化为主，framework_spec §7.2）。

### 8.2 门槛判定：M2 **Go（修正设计后启动）**

- 肝 bulk 覆盖达标（雄每组 4、10 年龄点）→ M2 试点可以启动，但**推断主力改为 bulk 序列**（双转折点 + CI 在 bulk 层估计）；scRNA（droplet 6 组每组 1–3 只 / FACS 3 组）多数年龄×性别组 <3 只，按"每组 <3 只不进推断"纪律降为细胞类型分解的描述性/池化聚合层。
- M3 图谱形态在 M2 跑出 CI 宽度后定夺：bulk 17 器官双转折为主图谱，单细胞分辨率依赖增援数据（如 cellxgene census 的小鼠多组织年龄序列）——该增援检索属 M6 性质，先登记不执行。

### 8.3 仲裁记录（2026-12-11，axis2 质疑 → series matrix 原文定论）

axis2 工程质疑 plato 的 FACS 更正，主张"GSE132042 有 932 个 facs 样本跨 10 年龄组、MANIFEST 不用改"。plato 推送仲裁 kernel（`plato-m1-geo-sm-audit` v1–v3，直接下载 series matrix 原文解析），**裁决：plato 对，axis2 错**。证据链（全部本地产物，`results/m1_geo_audit/`）：

1. **GSE132042 是 SuperSeries**（标题"Tabula Muris"，n=996），其 SubSeries：GSE132040 = **"Tabula Muris Senis: Bulk sequencing"（947 样本）**、GSE109774 = 原 Tabula Muris（2018，20 组织 3 月龄 16 只，230 样本）、GSE149590 = TMS 指针系列（仅 10 个占位样本 `tabula-muris-senis-droplet`/`-facs`，**单细胞 raw 数据在 AWS S3，不在 GEO**）、GSE193093 = 异种联体共生 FACS（5 占位样本）。
2. axis2 报告的"10 年龄组 × 17 组织 × 雄4+雌2（24/27 月仅雄4）"的 ~932 样本 = **GSE132040 bulk 设计**（Schaum 2020，947 样本），被 SuperSeries 继承进 GSE132042——axis2 把 bulk 误标为 facs。
3. GSE132042 series matrix 的 characteristics **根本没有 method 标签**（v3 实测 uniq 值仅 Sex/age/tissue，method 列探测 = None）——axis2"characteristics 明确含 facs/droplet 方法标签"的说法与原文不符。facs/droplet 字样只出现在 GSE149590 的占位样本标题里。
4. 算术互斥：932 个 SS2 文库需 ≥41 只小鼠（932÷23 组织），而官方 FACS 细胞元数据（AWS S3，即 GSE149590 指向的官方桶）只有 21 只、3/18/21/24m。
5. GSE109774 恰是 16 只小鼠（3 月龄）——axis2 产物中若出现 16 只口径，属混入 2018 年原 TM 系列。

**结论**：plato MANIFEST 行 2/3 维持更正不变；"TMS 单细胞 6–15 月无覆盖、bulk 为唯一密集序列、M2 以 bulk 为主力"的设计修正维持。axis2 侧 MANIFEST 的 GSE132042 FACS 行确需修正（其 kernel 解析方法本身可复核：本仓库 `notebooks/geo_series_matrix_audit/` 可一键重跑）。

**FACS 年龄分布对齐行（2026-12-12 增补，供 axis2 审计 kernel 一行对齐）**：官方 FACS 21 只的年龄×性别分布 = **3m 5M+5F / 18m 2M+2F / 21m 3F / 24m 4M**（无 6/9/12/15/27m；权威源 = AWS S3 `tabula-muris-senis-full-metadata.csv`，逐组织×年龄×性别明细见 `results/m1_tms_counts_v2/animals_by_method_tissue_age_sex.csv`，kernel v8/v9 产出）。注意 series matrix 层无 method 标签，此分布只能从 S3/figshare 官方细胞元数据得出——axis2 侧若在审计 kernel 中加一行 S3 元数据的 `method×age` 列联表，即可与 plato MANIFEST 行 2 完全对齐。

## 9. 偏差记录

| # | 事项 | 处理 |
|---|---|---|
| 1 | 计划中"TMS/MACA"被写作两个来源；核实确认 TMS 与 "Mouse Aging Cell Atlas" 是同一数据集（NIA 口径），GSE132901 是另一小型 Calico atlas（仅 2 年龄点） | 已在 MANIFEST 与本报告 §1 澄清，避免后续重复引用 |
| 2 | eLife 62293 称 FACS "collected from 16 mice"，与 axis2 kernel v6 核实的逐组织动物数表面冲突 | 判定为该论文自身分析子集口径；MANIFEST 备注栏已登记两种口径，M2 元数据统计时以原始 metadata 为准（本报告 §8.1 即以此为准执行） |
| 3 | 计划称 droplet"1–30 月龄约 10 个年龄点"；实际 droplet 仅 6 组，10 点属于 FACS/bulk | §3 表已更正；对图谱可行性的影响见 §1/§5 |
| 4 | 锁定指令将 GSE132901 记为 "Calico bulk"；实际为 10x scRNA（GEO 页核实：21 库 H5，每动物×组织 2 技术重复） | 锁定文档按 scRNA 口径书写并登记 P3（技术重复按动物合并）；bulk 口径的"不承载成熟完成点"结论不变（该数据集无论如何无幼龄端） |
| 5 | 计划文件 §九 由用户直接修订（dualaxis 改为只读依赖；plateau 模块先在本仓库实现并测试，稳定后经 axis2 侧评审+用户批准合并） | 已重读确认；M2 实现模块时按此执行 |
| 6 | **axis2 MANIFEST 的 GSE132042 FACS 行记录有误**（"10 年龄组、每组织×年龄雄4+雌2"——实为 GSE132040 bulk 设计误记；实测三源一致：FACS 仅 3/18/21/24 月、21 只小鼠） | plato 侧已按实测更正（MANIFEST 行 2）；axis2 侧文件为只读，**须由用户转告 axis2 工程修正其 MANIFEST**，本工程不越界改写 |
| 7 | kernel v1 曾把 subtissue 列误当 tissue 列（列名子串匹配顺序问题），得出"肝 droplet 仅 30m"的错误覆盖 | v9 改用显式列名修正；droplet 肝实际覆盖 6 年龄组 12 只 |
| 8 | 核实工具链备忘：S3 `full-metadata.csv`（56MB，带标签）= 权威元数据（与官方 processed 对象逐格一致）；figshare 逐组织 h5ad 为旧格式（obs 结构化 Dataset、categories 缺失，codes 不可直接解读）；本地→S3/figshare 链路严重限流（~10KB/s），此类下载统计一律走 Kaggle | 已写入 kernel 脚本注释与偏正经办 |
| 13 | axis2 质疑"932 个 facs 样本跨 10 年龄组"的根因：以平台/库信息推断 method 标签而非核对原文字段，把 SubSeries GSE132040 bulk（947 样本，经 SuperSeries GSE132042 继承）误标为 facs（§8.3 仲裁定论，2026-12-12 用户采纳后教训入库） | 归属核查三步法升格为常规规程（§2 增补：Series_relation → characteristics 原文 → 样本数 vs 动物数算术互斥）；仲裁 kernel（notebooks/geo_series_matrix_audit/）与证据链（results/m1_geo_audit/）保持可复跑，作双工程共用裁决证据；编号衔接：#9–#12 见 docs/m2_liver_pilot_report.md §6 |

## 10. 下一步

1. ~~用户批准划分~~ → 已批准并锁定（docs/m1_split_lock.md）；本报告与锁定文档 commit 后 M2 开工。
2. M2 肝方法学试点（Go/No-Go）：肝组织 bulk（GSE132040）+ FACS/droplet 伪批量双轨评分 → segmented 回归 + bcp/mcp 敏感性 → CI 输出；plateau 模块在本仓库内实现（计划 §九修订版），判定与边界情形写法沿用 stage3_report.md §6 范式。
3. M2 期间并行：第 2 项（adt8307 条款）与第 3 项（GTEx 分布）核实。
4. M6 青春期补点检索入口（HCATA 地图）只登记不执行；待 M2 置信区间宽度可接受与否再决定（用户裁决确认）。
