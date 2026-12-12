# M4 预登记：GTEx 人类侧有界收尾（跑批前冻结）

日期：2026-12-12。状态：**冻结**——本文件在 GTEx 任何结果查看之前 commit；跑批依据本文档执行，不再开新分支。修订依据：docs/plan_amendment_v2.md（commit 439dff2）。

## 1. 范围（有界，跑完即关）

GTEx v8 开放访问 bulk RNA-seq（成人全龄段），逐组织 aging 轴评分 → 线性 vs 断点判定；成熟完成点按设计不可估，文档化结案。**不做** func 标志分析（func 语义 bulk-only 终局，人类侧不新增判定）、不做物种换算（v2 已取消）、不做 per-sex 断点拟合。

## 2. 数据

- 表达：逐组织 TPM gct（`https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_<tissue>.gct.gz`，单个 15–60 MB，避开 1.6 GB 全量矩阵）。
- 注释：`annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt`（SAMPID → SMTS/SMTSD、AGE（岁）、SEX）。SAMPID 截断到捐赠者 15 位与 age bin 计数表（data/slim/gtex8_rnaseq_tissue_agebin_counts.csv）核对。

## 3. 组织面板（预注册，14 个 GTEx 组织，与小鼠器官面板对应）

| 小鼠器官 | GTEx SMTSD |
|---|---|
| liver | liver |
| lung | lung |
| muscle | muscle_skeletal |
| pancreas | pancreas |
| spleen | spleen |
| heart | heart_left_ventricle |
| kidney | kidney_cortex |
| brain | brain_cortex |
| skin | skin_sun_exposed_lower_leg |
| small_intestine | small_intestine_terminal_ileum |
| WBC / 血 | whole_blood |
| 脂肪（BAT/GAT/SCAT/MAT 合并对应） | adipose_subcutaneous, adipose_visceral_omentum |

bone/marrow 在 GTEx 无对应席位，如实排除。

## 4. 管线与判据

- 评分：log2(TPM+1) → rank_score（aging_high/aging_low 基因集，人-鼠基因名大小写折叠匹配；TS v2 实证直配可达，记录实际覆盖率）。
- x = 年龄段中点：20-29→24.5, 30-39→34.5, 40-49→44.5, 50-59→54.5, 60-69→64.5, 70-79→74.5（六个 bin）。bin 内样本 n<3 的 bin 弃用（记录）；组织总样本 <20 或可用 bin <4 → 该组织判"不可估 by design"。
- 主判定：linear vs 1-break，ΔBIC ≥ 6 才为候选断点（m2_method_registration §2 冻结）；bootstrap n=4000、seed=20261211+组织序号、min_levels=2；CI 宽 >0.6×跨度或贴端点 → 无法估计（ci_reportable 冻结判据）。2-break ΔBIC 仅记录不解释（6 个 x 层级，结构性过拟合风险）。
- 方向 sanity：逐组织 Spearman ρ（预期 >0）；逐性别方向记录（descriptive），不做逐性别断点。

## 5. 预期结果（预登记，跑后对号入座）

- **E1 方向**：绝大多数组织 aging 评分随年龄段上升（ρ>0），与小鼠 16/17 器官线性上升一致。
- **E2 结构**：多数组织 ΔBIC_1brk < 6（近线性）；即便个别组织 ΔBIC≥6，其 CI 按冻结判据大概率"无法估计"。这与 Shavlakadze 等独立报道的人类成年线性主导一致。
- **E3 成熟完成点**：**by design 不可估**——GTEx 无 <20 岁锚点（轴起点 24.5），bin 宽 10 岁、每 bin 仅 6 层级；成熟完成点（小鼠侧 0.5–5 月，人类折算 <20 岁）落在数据覆盖之外。此结论为结案性文档化，不试图补点（M6 增援已全拒关闭）。
- **E4 func**：不做。func 维度人类侧维持"公共数据 + 锁定判据下不可判"的 bulk-only 终局措辞。

## 6. 论文措辞绑定

M4 结果只用于：①"人类成年后衰老轴近线性，与小鼠 bulk 面板一致"（主推断句）；②"成熟完成点在人类公共数据中同样不可估"（与小鼠侧 α/判别器不可判衔接）。不新增主结论；肝减速探索性等级不受影响。
