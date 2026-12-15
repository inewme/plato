# M1c 替代分析预注册：per-gene 分段回归计数验证"结构缺失"稳健性（post-review registered; one-shot）

日期：2026-12-13。状态：**预注册冻结，早于 kernel 推送与任何结果查看**。对应独立复审轮大工作量项 M1c（"per-gene 分段回归计数 / 细胞类型伪 bulk"）。用户裁决（2026-12-13）：能用 Kaggle 就用 Kaggle。执行路线：Kaggle kernel `plato-m8-pergene-seg`（单数据集 notebook、Save & Run All 同纪律）。

## 1. 目的

独立复审轮质疑点：M3 的"双转折 0/17、16/17 近线性"是否是**轴评分聚合的伪影**——逐基因水平是否存在广泛非线性、而轴评分把基因级非线性聚合抵消为线性？本分析在逐基因水平重算分段回归计数，与轴级判定并列，作为"结构缺失"的替代分析稳健性验证；同时为 Schaum 和解（§7 条 5：基因级非线性位移与轴级线性不矛盾）提供本管线内的直接证据。

**本分析不改变任何冻结判定**——判定以已冻结 M3 工件为准；本模块只登记替代分析结果。

## 2. 数据与预处理（冻结）

- GSE132040 bulk counts（GEO suppl `GSE132040_190214_...BHHMFWDSXX.csv.gz` + `GSE132040_MACA_Bulk_metadata.csv.gz`），与 M2/M3 内核完全同源同路径。
- 归一：CP10K + log1p（`norm_log` 同 utility kernel），基因过滤：每器官内检出（count>0）样本比例 ≥ 20%。
- 分析单元：逐样本（同 M3 bulk 口径）；逐器官 × 逐性别（雄性主推断、雌性描述性）。
- 拟合器：快速网格版——断点网格 = 内部年龄点 x[1:-1]（同 M3/ENCODE4 内核的内部时点约定），逐格解析 OLS；BIC 公式同 M2 方法登记（`n·ln(SSR/n) + k·ln(n)`，k=2/3/5）。说明：此拟合器为替代分析专用简化实现，不用于重算 M3 判定（M3 判定以原内核 scipy 版为准）；两者对肝雄性 aging 轴的 ΔBIC 差异若 >1 单位，在报告中如实登记为口径差。

## 3. 判据（冻结，bulk 符号约定）

- ΔBIC_1brk = BIC(线性) − BIC(单断点)，过线 ≥ +6。
- ΔBIC_2brk = BIC(线性) − BIC(双断点)，过线 ≥ +6（vs 线性口径，同 M3 verdicts CSV）。
- 过线基因的方向标注：seg2 斜率 / seg1 斜率（1-brk）；2-brk 报 seg3/seg1。

## 4. 预注册预期（先于结果查看冻结）

- **P1**：全基因 1-brk 过线比例显著大于轴级 1/17 的格局（预期 >10% 的基因在 ≥1 器官过线）——若成立，则"轴级近线性"不是判据的普遍不可检出伪影，而是面板聚合性质；若不成立（基因级也几乎全线性），则登记为"本管线判据在基因级同样低检出的另一证据"。
- **P2**：aging 面板基因（aging_high/low 各 300）的过线比例与全基因同量级——支持"聚合抵消"解释（评分平均化基因级结构）；若面板基因过线比例显著更高，则"0/17 双断点"的稳健性需重新审视，如实报告。
- **P3**：肝雄性过线基因的断点年龄分布——与轴级肝减速点（t2 CI [4.5,16.5]、HPD [4.5,13.5]）的峰位重叠度只作并列观察，不构成判定回调。
- 任何与预期不符的结果按 as-is 纪律如实报告，不迭代调参。

## 5. 输出

- `results/m1c_pergene/pergene_segsummary.csv`（逐器官 × 逐性别汇总行）
- `results/m1c_pergene/pergene_liver_func.csv`（肝 func 44 基因逐基因判定行）
- `results/m1c_pergene/pergene_report.md`（判读报告，含 P1–P3 对账）
- kernel 输出原始 CSV 同目录归档。

## 6. 细胞类型伪 bulk 版（不在本轮执行）

需 TMS droplet 全量矩阵（数十 GB），本地与 Kaggle 单数据集 kernel 均超配额；且 M2 func 单细胞试点已给出伪批量 LOO 结构判定（δ_noise 114.7 vs δ_bio 4.95）——伪 bulk 路线的结构信息已被覆盖。登记为 v2 项，不重复执行。

## 7. U8 补档重跑登记（2026-12-15，第二轮审稿 U8；判据零改动）

第二轮审稿 U8 指认 v1 执行缺陷：per-gene pass flags 仅 liver 归档，其余器官只有率，预注册统计量未全量归档。补档方式：kernel `plato-m8-pergene-seg` 重跑（本地脚本 v2 = Kaggle **version 5**，2026-12-15 20:33 推送；v1 执行期的 v1–v4 为调试链），数据/归一/拟合器/判据与 v1 **逐字相同**（同 commit 链、同 GSE132040 路径、同快速网格拟合器、同 ΔBIC≥+6 bulk 符号），仅输出层扩展：新增 `pergene_allorgans_pergene.csv`（全部器官 × 性别 × 逐基因 flags，含 is_aging_high/is_aging_low/is_func44）；`pergene_liver_pergene.csv` 保持同名同列输出以承接 v1 工件。**确定性自检锚点**：管线无随机性，v2 的 liver 子集必须与 v1 归档文件逐值一致——若不一致即登记为执行差异并逐行定位，不得静默覆盖。判定（P1–P3 对账）以 v1 工件为准不变；v2 只补归档与可审计性。

### 7.1 自检执行与结果（2026-12-15，Kaggle 侧自检 kernel plato-m8-u8-archive v3）

自检在 **Kaggle 侧执行**（本机→Kaggle blob 直连被限速，114 MB 全器官 CSV 本地拉取不可行；kernel_sources 挂载 v5 输出，只回传小工件——v1 锚点哈希本地预计算内嵌）。结果（results/m1c_pergene/u8_selfcheck.{csv,txt}）：

- **锚点通过**：v2 全器官文件 liver 子集（79,599 行，17 器官全表 1,466,874 行）与 v1 归档逐值一致（canonical sha256 `7922832f…` 双侧相同）；v5 直接 liver 文件与全器官衍生 liver 子集 canonical 一致。
- **管线确定性确认**：`pergene_segsummary.csv`、`pergene_break_distribution.csv`、`pergene_sanity.csv` 三件与 v1 **字节级一致**。
- **deviation ⑥（列布局，非内容）**：v2 的 `pergene_liver_pergene.csv` 输出比 v1 多前置 `organ` 列（输出层扩展副作用），字节哈希因此不同——值恒等已由 canonical 校验证明；承接 v1 列布局的副本为 `liver_v2_canonical.csv`（v1 列序，7.0 MB，已归档）。预注册文字"同名同列"按此更正登记，不重跑 v6（列序为外观项）。
- **归档位置**：全器官 CSV（114 MB，1,466,874 行）以 Kaggle kernel 输出为持久归档（plato-m8-pergene-seg version 5 + 自检 kernel plato-m8-u8-archive version 3，后者含逐文件哈希对照表）；超出 GitHub 单文件 100 MB 限制不入 git 仓库，本地全量副本可在链路恢复后经 `kaggle kernels output` 补拉。本仓库归档：u8_selfcheck.{csv,txt}、liver_v2_canonical.csv、自检 kernel 日志。
- 自检 kernel v1（挂载路径名探测缺失）与 v2（hash 对象漏 .hexdigest() 致一行恒 False）失败链如实登记；v3 干净通过。
