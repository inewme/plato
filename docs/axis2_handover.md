# axis2 交接说明（一页）

日期：2026-12-12。交付物 tag：`v1.0-atlas-audit`（plato 仓库）。用途：axis2 框架论文"靶坐标"章节直接引用。

## 核心结论（三句）

1. **靶坐标在公共数据中不可定位**：成熟平台"达峰—平台—衰退"三段结构（双转折）在小鼠 17 器官 bulk aging 轴上 0 席命中；唯一的肝单转折减速（ΔBIC1 8.6，斜率比 0.396）因验证集不含肝而维持**探索性**等级。func（功能标志）维度的转折点语义在 bulk 与单细胞两条通路上均**在公共数据 + 锁定判据下不可判**（信噪比 δ_noise/δ_bio ≈ 23×；单细胞无第二数据源）。
2. **现有知识能给出的最短区间（第一代）**：生理学直接测量锚定——小鼠肝功能平台起点 **0.5–1.2 月**（CYP 活性 PND 15–25、白蛋白 PND 21–35）；小鼠脑视觉功能 **~1 月**（PND 24–31）；人侧端点谱 0.25–2 岁（肝）/3–6 岁（视锐度）。出处与证据等级见 `docs/literature_anchored_interval.md`。
3. **什么数据能定位它**：同批动物双标志（func + 成熟标志）、2–15 月 6 年龄点 × 4–6 只（**24–36 只**）、snRNA ≥5k 核/组织——只有钉死成熟贡献比例 α 才能把条件区间收敛为真区间。规格全文见 `docs/spec_future_data.md`。

## 不可辨识/不可判结案清单（措辞口径，引用时保持原文）

- α 不可辨识：观测 = α·成熟 + 衰老，单方程两未知；α∈{0,0.2,0.4,0.6} 条件映射表见 `docs/p3_alpha_mapping_report.md`（非区间估计）。
- 判别器不可判：跨器官四分支命中"不可判"（可用器官 1<6），成熟完成点解释与衰老速度解释**并存如实报告**。
- func 终局：bulk-only + 组成效应解释；"在公共数据 + 锁定判据下不可判"，**禁写"不存在"**。

## 与 axis2 的接口（对靶坐标章节的直接支撑）

- **组成效应证据对**（axis2 SVZ 翻转案例的第二例）：肝细胞池化 func 1–21 m 平坦（4383–4956）而 bulk func 大降；Kupffer（23 → −2069 @30 m）与 NK（−506 → −1455 @18 m）特异下降 → bulk 信号被细胞组成漂移主导。axis2 论文可引用为"bulk 轨迹不能直接当作靶坐标读出"的跨组织证据。
- **方法复用**：singscore 型 rank_score（aging_high/low 各 300 基因）+ 分段回归/贝叶斯 change-point + 冻结判据（ΔBIC≥6、bootstrap CI-only 报告纪律），utility kernel `williamhlq/plato-plateau-assets` 可直接挂载。
- **重编程接口含义**：靶坐标若存在，其可操作化依赖 §2 的双标志实验；公共数据侧的坐标搜索已在预注册判据下穷尽（审计四道门槛量化：信噪比 23×、双转折 0 席、判别器 1<6、人类侧无 <20 锚点）。

## 交付索引

| 交付 | 文件 |
|---|---|
| 计划修订 v2（研究问题三问） | docs/plan_amendment_v2.md |
| M3 图谱审计 | docs/m3_atlas_report.md（e609842） |
| M5 验证回放 | docs/m5_replay_report.md（b06ed1d） |
| M4 人类侧有界收尾 | docs/m4_gtex_report.md（跑完即关） |
| 文献锚定区间 | docs/literature_anchored_interval.md |
| α 条件映射 | docs/p3_alpha_mapping_report.md + results/m3_alpha_mapping/ |
| 未来实验规格 | docs/spec_future_data.md |
| 论文初稿 | docs/paper_draft.md（等用户审） |
