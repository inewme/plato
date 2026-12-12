# Paper Draft (English skeleton v0.1 — for bioRxiv preprint)

> Status: EN skeleton generated from frozen Chinese v1.1 (2026-12-12). Section bodies to be expanded in full EN pass. Preprint checklist at bottom.

## Title

The maturity plateau is not locatable in public data: a preregistered audit, first-generation physiological anchors, and a future-data specification

## Abstract (draft EN)

Whether a "reach-plateau-decline" three-segment structure — and hence a locatable maturity-completion point — exists in aging-axis trajectories has been proposed as an actionable target coordinate for reprogramming dose control. We audited this question under a preregistered, frozen criterion framework (ΔBIC ≥ 6 model comparison, bootstrap breakpoint CIs with CI-only reporting discipline, one-shot validation replay, a four-branch discriminator). Across 17 organs of the mouse bulk aging atlas (GSE132040), dual breakpoints were supported in 0/17 organs and a single breakpoint only in liver (ΔBIC 8.6; deceleration, slope ratio 0.396), which we downgrade to exploratory: it is the sole survivor of multiple testing and the locked validation sets contain no liver. The discriminator hit its "inestimable" branch (usable organs 1 < 6); the functional-marker (func) dimension is bulk-only and inestimable on public data (single-cell route structurally blocked, no second data source). In human GTEx v8, adult aging axes (24.5–74.5 y, 13 tissues) are near-linear in 13/13 tissues, and the maturity-completion point is inestimable by design (no <20 y anchors). Cell-type-resolved analysis shows the aging-func signal is cell-type-specific — hepatocyte func is flat from 1–21 months while Kupffer (23 → −2069) and NK (−506 → −1455) drop sharply — a composition-level evidence pair replicating the axis2 SVZ composition-flip lesson. As constructive outputs we provide (i) first-generation physiological anchors with the completion point defined as the last function to mature — mouse ≈ 2 months (conservative band 1.4–2), human ≈ 18–20 years (band to 25) — with sexual maturation retained as a measurable lower-bound landmark; (ii) a derived, testable observable: the post-pubertal maturation tail W = completion point − sexual maturation (mouse 18–32 days; human 0–6 years), proportionally conserved across species; and (iii) a minimal future-experiment specification (same-batch dual-marker design, 6 age points 2–15 months × 4–6 mice, snRNA ≥ 5k nuclei/tissue, 24–36 animals) whose rationale is to pin the unidentifiable maturation-share α and collapse conditional intervals into true intervals. All statements of non-locatability are made under public data + locked criteria; we do not claim nonexistence.

## Section map (1:1 with Chinese draft)

- §1 Framework and preregistration — three contributions: (1) preregistered criterion framework (methods); (2) non-locatability audit (four quantified gates + first-generation anchors + conditional mapping + replay 3/3 tissue-level PASS with cell-type level not-executable); (3) composition-effect evidence pair (hepatocyte flat vs Kupffer/NK drop; second instance of the axis2 SVZ lesson).
- §2 Data — mouse bulk GSE132040 (17 organs × 10 ages, male main inference); validation GSE132901 (Calico) + Tabula Sapiens v2; human GTEx v8 13-tissue panel (geneset folded match 267/300, 238/300); evidence-grade downgrade statement (no independent discovery-side replication).
- §3 Result I: structure audit — gate 1 SNR (func δ_noise/δ_bio ≈ 23×), gate 2 structure (0 dual, 1 single-break organ, no liver in validation).
- §4 Result II: one-shot validation replay — Calico tissue-level PASS 3/3; cell-type not-executable (animal-column inconsistency; biased barcode join 0.03–0.90); TS v2 expected-inestimable confirmed; HCALA seat vacant.
- §5 Result III: gates 3–4 + anchors — discriminator inestimable; GTEx near-linear 13/13; alpha conditional mapping (α=0 column is reductio-demonstration, read as α-tier trend); physiological anchors (completion point = last function to mature); §5.6 tail length W.
- §6 Specification and intervals — dual-marker spec; closing-out table of all inestimable items.
- §7 Limitations — incl. Schaum reconciliation: gene-level LOESS nonlinear shifts are compatible with axis-level near-linearity; this work is their axis-level formalization and preregistered check.
- §8 Data and code availability — commit chain, Kaggle kernels, OSF/Zenodo DOI (to be filled after upload).

## bioRxiv preprint checklist (user-executed)

1. Confirm EN full draft (expand skeleton bodies; current = v0.1 skeleton).
2. Figures: results/figures/fig1–fig3 (300 dpi PNG; vector PDFs to be exported on request).
3. OSF/Zenodo archive DOI first (docs/zenodo_osf_archive.md §2) — cite DOI in §8.
4. bioRxiv account → new submission → type "New Results" → upload MANUSCRIPT + figures + SI (docs archive zip) → suggested moderators: bioinformatics / developmental biology / aging.
5. Licenses: CC0 for data package; preprint under CC-BY 4.0.
6. Author list, ORCID, funding statement — **user decision** (per closing discipline, agent does not submit).
