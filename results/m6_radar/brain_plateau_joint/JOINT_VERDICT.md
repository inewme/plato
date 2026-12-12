# 联合曲线判定（脑 func 平台起点 · 跨队列合成首次实测）

日期：2026-12-13｜kernel：williamhlq/brain-plateau-joint-v1（v7，修复链 v1–v7 全程 commit 留痕）
判据：沿用 ENCODE4 增补预注册（dd82fc3）冻结条款；跨队列合成合法性按用户裁决（合成=预期级操作，量纲归一需预注册）。

## 数据源命中情况

| 源 | 状态 | 点 |
|---|---|---|
| ENCODE4 皮层（snRNA, parse） | ✓ 196 bundles | 0.13/0.33/0.47/0.83/1.2/2.0 月（n=2019–12161） |
| TMS FACS Brain_Non-Myeloid | ✓ 626/7249 核过面板检出门槛（8.6%） | 3 月(n=319)/18 月(n=137)/24 月(n=170)；门槛 100（FACS 深度，如实注记） |
| BrainAging census snRNA | ✗ 退出——数据仅 4wk/90wk 两点（论文时序在 spatial 部分），无 2–6 月密度 | — |
| GSE298260 PFC | ✗ 仅 RAW.tar，无 processed——交叉核验跳过（诚实） | — |

## 判定结果

- 点拟合 ΔBIC=2.28（<6）→ **平台不支持**；bootstrap 500× median 2.29，le-6 比例 0；break CI [18,18]。
- **关键阻断**：2→3 月跨队列跳变（ENC4@2m 469 → TMS@3m 851，+81%）无法用生物学解释——FACS 全细胞 vs snRNA 核的 panel 检出率与分布基线不同，量纲不可直接拼接。完成点判定从"缺数据"升级为"**跨队列量纲跳变**"。
- 联合曲线老年段：TMS 18→24 月缓降（319→291，−9%）= 脑 func 老年缓降的独立数据集确认（与 ENCODE4 四组织、TMS droplet 相互独立）。

## 结论

1. 跨队列合成（用户方案）在工程上完全可行（9 点成型、流式评分管线建成），但**量纲归一前提被证伪**：无同基准的跨数据集评分不可直接相加。合成合法化需要（a）同一评分管线+同一参考分布归一（预注册），或（b）同动物配对（规格表）。
2. 公共数据 2–6 月密度缺口仍未闭合（BA snRNA 两点、PFC 无 processed、TMS 无 1 月脑）。
3. 完成点（脑）维持第一代定位：文献锚 ~2 月 + ENCODE4 皮层 2 月仍在升（方向互证）；CI 化仍需规格表实验或未来数据（雷达重开条件不变）。

## 面板方向性教训（累计第 4 例）

ENC4 皮层单组织曲线振荡无单调升势（与四组织联合形态不同）——单组织面板方向不可预设，一切以逐点实测为准。

## 文件

joint_curve.csv / plateau_ci.csv / cross_validation.csv / kernel_log.txt / figure.png（本目录）；kernel 修复链 notebooks/m6_brain_plateau_joint/。
