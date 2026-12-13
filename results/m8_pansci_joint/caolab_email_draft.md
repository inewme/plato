# 联系 Cao lab 请求 PanSci plate→age/genotype 映射表（邮件草稿，发送前需用户审阅并署名）

**To**: Junjie Xia / Chao Cao lab（Lu, Xia et al., "Tracking cell-type-specific temporal dynamics in human and mouse brains", Cell 2023, PMID 37774676 — 通讯作者邮箱以论文署名页为准）

**Subject**: Metadata request for GSE212606 (PanSci brain companion series): per-plate age/genotype mapping

---

Dear Dr. [Xia / Cao],

We are a small preregistered analysis group working on a transcriptomic audit of the maturation-completion point in public data (frozen criteria, one-shot validation replays; manuscript available on request). Under a preregistered plan we are attempting a single joint plateau-onset analysis of the cortex functional-gene panel across the postnatal window, joining ENCODE4 postnatal snRNA (PND4–2 months) with the PanSci brain companion series GSE212606 (3/6/12/16/23 months, WT).

The data themselves are fully accessible and our pipeline is ready: the RAW.tar annotation (1.47M nuclei) indexes samples as EasySci_<plate>.<barcode>, and SRA run aliases (GSM6538356_r1–r192) map one-to-one to these plate indices. However, we have not found a plate→age/genotype mapping in the GEO annotation columns, SRA biosample attributes (no age field), or the GEO supplementary documentation. The PMC-hosted supplementary tables (NIHMS1929266-supplement-MMC1–6.xlsx) appear to be the intended source, but our automated access attempts are blocked by the download protection; we are retrieving them through the web interface and will proceed if they contain the mapping.

If the SI tables do not carry per-plate age/genotype, could you kindly point us to (or share) the metadata table linking EasySci plate indices to donor age, genotype (WT vs 5XFAD), and sex for the brain companion series? We will register the provenance in our preregistration record and cite the dataset accordingly. No raw data are needed — the mapping table alone would unblock the analysis.

Thank you for your time, and for the remarkable PanSci resource.

Sincerely,
[用户署名 + 单位]
