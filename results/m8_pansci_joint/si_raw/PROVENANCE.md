# PanSci paper SI tables — provenance (author-side path 1)

Source: PMC NIHMS1929266 supplementary files (6 xlsx), manually downloaded
2026-12-14 after automated retrieval was blocked by PMC reCAPTCHA on every
entry route. Files copied as-is from ~/Downloads, never modified.

Contents verified 2026-12-14:
- MMC1/S1A: animal-level metadata (41 animals: EdU_1..38 + PBS_1..2).
  Fields: Mouse_id, Genotype (WT/5XFAD), Aged group (Young/Adult/Aged),
  Gender, Age(Days) 48-685, EdU labeling schedule, per-animal cell counts.
- MMC1/S1B: main cell type annotation counts + marker genes.
- MM2 (S2A/S2B): newborn cell type DGE (genes/peaks).
- MMC3 (S3A/S3B): cis-regulatory linkages; TF correlation.
- MMC4 (S4A-C): trajectory DGE / DAR / TF motifs.
- MMC5 (S5): Young/Adult/Aged DGE in progenitor cells.
- MMC6 (S6): human sample metadata (n=7, ages 70-94).

Key negative finding (closes author-side path 1):
No SI table carries plate, library, RT-barcode, or per-cell sample keys.
S1A is animal-level for the EdU pulse-chase cohort only (48-685 days,
Young/Adult/Aged), which does NOT correspond row-wise to the merged-atlas
brain WT age labels (03/06/21_months, continuous ages absent). Therefore
the SI route cannot supply the age mapping for the preregistered joint
curve; the merged-h5ad obs extraction + RT-barcode join (kernel
plato-m8-pansci-joint v22) remains the necessary and sufficient route.
SI tables are retained as provenance and cross-check material only;
no criterion or number in docs/pansci_prereg.md is affected.
