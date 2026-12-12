# M5 验证集回放报告（一次性、预注册预测逐条判定）

执行日期：2026-12-12。锁定条款：docs/m1_split_lock.md §2.1/§2.2/§2.3（回放前不得修改）；评分/伪批量/基因集 = 发现集定稿口径（m2_method_registration §4）。本轮回放不迭代参数、不回调、不因结果不佳重跑——kernel 版本链中的修复均为**工程性修复**（环境依赖/解析格式），见 §3 偏差记录，未触碰任何判读规则。

产出：results/m5_calico/、results/m5_ts/。HCALA 席位（§2.3）：默认空缺维持——任务 3 三候选核实全部不达标，无席位激活，本轮无 HCALA 回放。

---

## 1. GSE132901 Calico 回放（肾/肺/脾，雄 4 幼 7–8m vs 3 老 22–23m）

### 逐条判定（split_lock §2.1）

| 预测 | 判定 | 明细 |
|---|---|---|
| **P1 方向**（各主要细胞类型伪批量 22–23m > 7–8m） | **细胞类型级：not_executable**；**全组织级（派生操作化）：PASS（3/3 组织）** | 见下两条 |
| **P2 范围限定**（不承载成熟完成点估计） | **recorded_by_design** ✓ | 仅 2 年龄点，未估任何 change-point |
| **P3 技术重复**（每动物×组织 2 库合并） | **executed** ✓ | 42 个 h5 → 21 个 animal×tissue 单元，每单元 2 库求和 |

**P1 细胞类型级 not_executable 的如实记录**（两条独立原因）：
1. **GCS h5ad 的 animal 列生物学不自洽**：动物 ID 1、3 同时出现在 age=0 和 age=1 组（一个动物不可能既幼又老）——该列实为批次/重复编号，不是生物学动物。v10 曾在此无效分组上产出"细胞群体级 16down/8up"结果，**已作废**（审计发现后废弃，不作任何判读依据）。且 GCS 对象的细胞类型标签为数字簇号（pred_type 0–12），命名级标签不可得。
2. **条码 join 有偏**：GCS 与 GEO RAW 条码 join 率 0.03–0.90 不等——跨文件标签迁移不可靠。

→ 细胞类型级 P1 以现有公共元数据**无法按动物聚合执行**，如实记 not_executable 并列出原因。不改变任何判读规则。

**P1 全组织级（派生操作化，RAW.tar canonical 口径）：PASS**：
| tissue | young mean（4 动物） | old mean（3 动物） | 方向 |
|---|---|---|---|
| Kidney | −116.4 | 261.8 | old>young ✓ |
| Lung | 344.3 | 465.8 | old>young ✓ |
| Spleen | −157.2 | 223.3 | old>young ✓ |

三组织衰老轴评分全部 old>young——发现集 TMS 同组织（肾/肺/脾）衰老侧方向信号在独立数据集复现，P1 组织级成立。

### 数据 Quirk 记录
- GCS h5ad X = 原始整数计数 ✓（ kidney 7,695 / lung 20,755 / spleen 26,843 细胞），但 var 仅 10,937 基因（HVG 子集）——评分基于子集基因空间，覆盖低于 bulk 口径，如实记录（GCS 侧仅用于细胞群体级尝试，已 not_executable；PASS 结论完全来自 RAW.tar 全基因空间）。
- GCS age 列编码 0/1，0=young/1=old 为标准编码假设；因 animal 列不可信，该假设未经动物级交叉验证（对已作废的簇级结果有效；对 PASS 结论无影响——RAW 侧 young/old 来自文件名，无假设）。

## 2. Tabula Sapiens v2 回放（描述性，split_lock §2.2）

| 预测 | 判定 | 明细 |
|---|---|---|
| **P1**（change-point 预期"不可判"） | **预期内结局确认** ✓ | 肾：仅 1 供者有年龄 → inestimable_too_few_donors；肺：3 个年龄水平 → inestimable；肝/脾：1-break ΔBIC<6 → monotonic（ΔBIC −0.9 / 0.2）。无任何结构可判——与锁定预期一致 |
| **P2**（>60 供者 func 不高于 <40；null 可接受，不判定） | **描述性记录，无判定** | 仅肝两侧各有供者：<40（36 岁 1 供者，func 15,343）vs >60（67 岁 1 供者，func 17,890）——方向反向（老供者更高），n=1 vs 1，无判定资格；肾/肺/脾无两侧供者。aging 轴同表记录 |

数据 Quirk：TS v2 figshare 为逐组织 28 个 h5ad（v4 错选 Bladder 单文件，作废）；X 为归一化值非原始计数（无 counts 层）——伪批量 sum 语义降级，已在结果中记录；基因匹配大小写折叠后 aging 268+235/600、func 31/44（人-鼠直配覆盖率，如实记录）。

## 3. 回放执行偏差记录（工程性修复，不触碰判读规则）

| kernel | 版本 | 偏差 | 性质 |
|---|---|---|---|
| plato-m5-calico-replay | v1–v2 | anndata 未装/装后 numpy 2.5.5 连带升级断裂编译依赖 → 全改纯 h5py（func 试点已验证路径） | 工程 |
| 同上 | v3–v5 | RAW h5 文件名格式（GSM…_Y1K1_…）解析修正 | 工程 |
| 同上 | v6 | GCS↔RAW 条码 join 率 0.03–0.90 有偏 → 改 GCS 主通路 | 工程+审计 |
| 同上 | v7–v9 | GCS animal/age 编码探查（age 0/1、animal 数字 ID） | 工程 |
| 同上 | v10 | 簇级 P1 运行成功，但**事后审计发现 animal 列生物学不自洽 → 结果作废** | 审计 |
| plato-m5-ts-replay | v1–v4 | anndata 同上；figshare 逐组织文件结构；人-鼠基因大小写折叠匹配 | 工程 |
| 同上 | v5–v6 | map_genes 索引/名混淆修复（v5 全 0 分根因）；counts 层探测 | 工程 |

全部修复仅涉及数据通路与解析；基因集、评分函数、伪批量规则、判读条款零改动。

## 4. M5 总判定（split_lock 词表）

| 验证集 | P1 | P2 | 结论词 |
|---|---|---|---|
| GSE132901 Calico | 细胞类型级 not_executable（原因已列）；全组织级 PASS 3/3 | recorded_by_design ✓ | `p1_tissue_pass_celltype_not_executable` |
| Tabula Sapiens v2 | 预期内不可判确认 ✓ | 描述性记录（n=1 反向，无判定） | `expected_outcome_confirmed` |
| HCALA | 席位空缺（无激活） | — | `seat_vacant_by_default` |

**诚实报告要点**：① Calico P1 在细胞类型级（锁定原文口径）未能执行——元数据缺陷是数据侧的，不是管线的；全组织级 PASS 是派生操作化，报告注明其非锁定原文口径。② 肝减速发现（M3）在验证回放中结构性测不到（验证集不含肝）——M3 报告 §5 降级标注的缺口在本轮得到确认。③ 发现集 aging 轴方向（肾/肺/脾 old>young）在独立 Calico 数据集复现——这是本轮唯一正向验证证据。
