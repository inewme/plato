# OSF/Zenodo 公开存档指引（预注册时间戳）

**【状态 2026-12-13】Zenodo 已完成（GitHub 联动路线）**：仓库 https://github.com/inewme/plato（master + tag v1.0-atlas-audit + tag v1.5-maturity-localization）；Release v1.5-maturity-localization（含归档 zip 资产）触发 Zenodo 自动建档 → **concept DOI 10.5281/zenodo.25146921**、version DOI 10.5281/zenodo.25146922。已回填论文 §8（中/英）。**【2026-12-17 作者裁决】OSF 不注册（Zenodo 存档承担第三方时间戳；§1.2 与附录 C note 2 的 OSF 承诺句已改写为 not pursued）。**【更新 2026-12-17】投稿版：tag v1.6-submission（805e827，v1.5.17 作者信息落稿）→ GitHub release（id 486617030）→ Zenodo version DOI **10.5281/zenodo.25334527**（concept 仍 25146921；IsVersionOf 关系经 DataCite 确认）；§8/附录 C note 2/cover letter 已回填该 DOI。**后续流程：新措辞修订 → 新 tag（v1.6+）→ 新 Release → Zenodo 自动出新 version DOI，**不覆盖**。注意：GitHub 联动版元数据由 Zenodo 自动生成（标题 "inewme/plato: v1.5-maturity-localization"），如需精修元数据（作者署名/描述/CC0）可在 zenodo.org 该记录页 Edit；OSF 项目仍未开（非必需，Zenodo DOI 已满足引用需求）。**【2027-01-02 对齐】** 冻结后一致性修订版 v1.5.21（post-freeze consistency pass；判据/数值/裁决零改动）提交后，cut tag **v1.7-submission**（指向 v1.5.21 最终稿 commit；正文 §8/附录 C note 2/cover letter 已改引该 tag）。**已完成（2027-01-02）**：master（含 v2 Regeneron 扩展提交）与 tag `v1.7-submission`（annotated tag 0f7ad58 → commit 2de66fc）已 push 至 origin；GitHub Release `v1.7-submission`（release id 506678192，published 2027-01-01T16:44:44Z）已创建；Zenodo 自动 mint 新 version DOI **10.5281/zenodo.25871821**（record id 25871821，created 2027-01-01T16:44:55Z，存档 `inewme/plato-v1.7-submission.zip` 85.3 MB；concept 仍 10.5281/zenodo.25146921，不覆盖 25334527/25146922）。**随后回填（v1.5.22）**：§8、Appendix C note 2、cover letter 已写入 25871821（DOI 行晚于 tag 快照，符合时间戳纪律），docx 重建并提交。**后续**：任何新措辞修订必须再出新 tag（v1.7+）→ 新 Release → 新 version DOI，不覆盖。过程/检索原始文件均已移入本地 `archive/`（已 gitignore，不随仓库发布）。原始指引保留如下。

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
