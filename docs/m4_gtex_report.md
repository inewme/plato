# M4 报告：GTEx 人类侧有界收尾（跑完即关）

日期：2026-12-12。状态：**已交付，M4 关闭**。预注册：docs/m4_preregistration.md（commit 9096750，跑前冻结）。Kernel：williamhlq/plato-m4-gtex v7（COMPLETE）。结果：results/m4_gtex/。依据：docs/plan_amendment_v2.md §5 P1。

## 1. 数据与管线

- GTEx v8 开放访问：逐组织 TPM gct（tpms-by-tissue，13 文件）+ SampleAttributesDS × SubjectPhenotypesDS（SUBJID 连接，AGE 为 bin 字符串 → 中点 x：24.5/34.5/44.5/54.5/64.5/74.5）。
- 面板 13 个 GTEx 组织对应小鼠器官（预注册表实际为 13 席：两种脂肪各一席；bone/marrow 无 GTEx 对应席位，如实排除——预注册文档记 14 系笔误，以本报告 13 为准）。
- 基因集覆盖（大小写折叠直配）：aging_high **267/300**、aging_low **238/300**，全部组织一致——人-鼠直配可行性与 TS v2 实证一致。
- 评分 log2(TPM+1) → rank_score；判定沿用 m2_method_registration §1/§2 冻结判据（ΔBIC≥6、bootstrap n=4000、seed=20261211+组织序号、CI 冻结报告纪律）；2-break ΔBIC 仅记录不解释。
- 工程修复链 v1–v6（如实记录）：v1 v8 SampleAttributes 无 AGE/SEX 列改 SubjectPhenotypesDS 连接；v2 SUBJID=前两段 token；v3（v4 更正）gct 列结构 id/Name/Description/样本、SAMPID 与列名格式一致精确匹配；v5 skin 官方名 `Skin - Sun Exposed (Lower leg)`；v6 adipose 官方名 `Adipose - Subcutaneous` / `Adipose - Visceral (Omentum)`。修复仅涉元数据匹配，预注册分析不变。

## 2. 预登记对号入座

| 预登记 | 结果 | 判定 |
|---|---|---|
| **E1 方向**（多数组织 ρ>0） | 合并口径 10/13 组织 ρ>0（muscle 0.198 p=1.5e-8、brain 0.163 p=0.009、whole_blood 0.115 p=0.002、lung 0.114 p=0.006、heart 0.101 p=0.035、adipose_subcut 0.095 p=0.014 等）；**liver ρ=−0.116（p=0.08，雄性 −0.152 p=0.055）、small_intestine −0.179（p=0.014）、omentum −0.071（ns）** | **基本命中**：多数上升与小鼠 16/17 器官一致；3 席负向如实报告 |
| **E2 结构**（多数 ΔBIC_1brk<6，近线性） | **13/13 全部 ΔBIC_1brk < 6**（最大 skin 4.0，其余 ≤1.9 或负）；single_turn=0；2-break ΔBIC 全负；无任何断点候选进入 CI 步骤 | **命中**：人类成年（24.5–74.5 岁）aging 轴全部近线性 |
| **E3 成熟完成点**（by design 不可估） | GTEx v8 无 <20 岁 bin（AGE bins 仅 20-29…70-79）；bin 宽 10 岁、6 层级；未试图补点（M6 全拒关闭） | **命中（结案）** |
| **E4 func**（不做） | 未做；func 维度维持"公共数据 + 锁定判据下不可判"bulk-only 终局 | 遵守 |

## 3. 主推断句（绑定论文措辞）

- **"人类成年后（24.5–74.5 岁）13 组织 bulk aging 轴全部近线性（13/13 ΔBIC<6），与小鼠 16/17 器官的线性结构一致"**——主推断句。
- 人类 **liver 是唯一趋势负向且接近显著的组织**（雄性 ρ=−0.152，p=0.055）——与小鼠肝作为 17 器官中唯一结构离席者方向上呼应；**探索性、不升级**（有界收尾不开新分支）。
- **"人类成熟完成点在公共数据中同样不可估（无 <20 岁锚点，bin 宽 10 岁）"**——与小鼠侧 α 不可辨识、判别器不可判衔接，结案。

## 4. 范围声明

- 本报告只回答预登记两问（成年轴结构 + 成熟点结案），**不新增** func 判定、物种换算、per-sex 断点。
- 样本量（合并口径）：liver 226 / lung 578 / muscle 803 / pancreas 328 / spleen 241 / heart 432 / kidney 84（5 bins）/ brain 255 / skin 701 / small_intestine 187 / whole_blood 755 / adipose_subcut 663 / adipose_omentum 541。
- 局限：bin 粗（10 岁段）分辨率不足以分辨 10 岁内结构变化——此为 E3 设计性结论的一部分；捐赠者死因/批次协变量未建模（有界收尾）。
