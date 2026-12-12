# OSF/Zenodo 公开存档指引（预注册时间戳）

目的：把预注册判据框架（贡献 1）固化为**第三方可验证的时间戳**。本文件给出精确的打包清单与上传步骤；上传需用户账号，agent 不代持凭证。

## 1. 打包清单（tag v1.0-atlas-audit + 后续 v1.2，即当前 HEAD）

| 类别 | 文件 |
|---|---|
| 计划与修订 | maturity_plateau_atlas_plan.md, docs/plan_amendment_v2.md |
| 预注册链（时间戳核心） | docs/m1_split_lock.md, docs/m2_method_registration.md, docs/m3_preregistration.md, docs/m3_discriminator_covariates.md, docs/m4_preregistration.md |
| 报告 | docs/m1_inventory_report.md, docs/m2_liver_pilot_report.md, docs/m3_atlas_report.md, docs/m4_gtex_report.md, docs/m5_replay_report.md, docs/m3_task1_func_scrna_pilot_report.md, docs/m3_task_order.md |
| 区间与锚点 | docs/literature_anchored_interval.md, docs/p3_alpha_mapping_report.md, docs/endpoint_sensitivity.md, docs/spec_future_data.md |
| 论文 | docs/paper_draft.md, docs/paper_draft_EN.md |
| 交接 | docs/axis2_handover.md |
| 数据清单 | MANIFEST.csv |
| 结果（只收判定表与评分表，不含日志） | results/m1_tms_counts_v2/animals_by_method_tissue_age_sex.csv, results/m2_liver_bulk/*.csv, results/m3_atlas_batch/*.csv, results/m3_atlas_liver/*.csv, results/m3_func_desc/*.csv, results/m3_alpha_mapping/*.csv, results/m4_gtex/*.csv, results/m5_calico/*.csv, results/m5_ts/*.csv, results/figures/*.png |
| 代码 | notebooks/**/*.py（不含 _run*/__pycache__/日志） |

打包命令（仓库根执行，PowerShell）：

```powershell
git archive -o archive\plato-v1.2-atlas-audit.zip HEAD
```

`git archive` 只打 git 追踪内容，天然排除 `_run*/` 中间产物——比手工选文件更可审计。

## 2. 上传步骤

1. **OSF（预注册时间戳，优先）**：osf.io 注册 → New Project（名 "Plato: preregistered audit of maturity-plateau locatability"）→ Upload files（上表清单 zip）→ **View licenses 选 CC0**→ Settings 设 public。OSF 上传时间的不可篡改性由 OSF 服务器记录，引用格式 `DOI 10.17605/OSF.IO/xxxx`。
2. **Zenodo（DOI 持久化，可后补）**：zenodo.org 用 GitHub 登录 → 把 plato 仓库推到 GitHub 后 Enable repository → release tag `v1.2` → Zenodo 自动生成版本化 DOI。
3. **GitHub remote**：仓库当前无 remote。`git remote add origin <url> && git push -u origin master --tags` 后 Zenodo 联动才可用。**此步需用户提供仓库 URL/授权，agent 不代建。**
4. 上传完成后：把 DOI 回填到论文 §8（数据与代码可用性）与 MANIFEST 头注，再 commit。

## 3. 时间戳纪律

- OSF/Zenodo 存档内容 = git tag 指向的快照；此后任何措辞修订必须出新 tag（v1.3+）并新增 Zenodo 版本，**不得覆盖已有版本**——这正是"预注册不可事后修改"的机器可验证形式。
