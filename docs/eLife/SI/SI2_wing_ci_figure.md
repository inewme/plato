# SI 2 — The two wing-level measured intervals: figure and provenance

**Status**: pre-submission SI item (registered since review round 1 as "wing CI 专属图：原始点 + 分段拟合 + CI 双面板"). Script: [notebooks/figures/si_wing_ci_figure.py](../../../notebooks/figures/si_wing_ci_figure.py) (reads existing artifacts only; no verdict refitting).

![Figure S1](figS1_wing_ci.png)

**Figure S1.** The two wing-level measured intervals — the first transcriptome-level consistency checks delivered under the locked criteria (§5.5). **(A) Muscle (ENCODE4 snRNA, gastrocnemius; descriptive grade).** Bundle-level panel scores (36 Parse sublibrary bundles per timepoint, 4 animals/point, 2 female + 2 male, sex-pooled design) with SEM; the red dashed curve is a **display-only** one-break piecewise fit on the frozen interior-timepoint grid (break at 0.833 months, matching the frozen grid point); the shaded band is the **delivered plateau-onset interval [0.833, ≤ 2.0] months** (upper bound at the grid edge → delivered grid-censored, one-sided; ΔBIC −12.9, bootstrap pass fraction 1.0, nucleus-level). Curve shape is descending-to-plateau (adult-muscle-fiber panel genes already highly expressed perinatally) — the interval tests adult-identity maintenance, not functional maturation. **(B) Liver (GSE58827 development series, GD17.5–D60; exploratory).** Per-sample panel scores (n = 3/timepoint) with timepoint means; display fit as in (A); the shaded band is the **delivered plateau-onset CI [0.016, 0.411] months** (ΔBIC vs linear 85.9, bootstrap success 1.0, FPKM-rank caliber — exploratory grade, pipeline deviation registered). Neither interval substitutes for a brain-side interval (§5.5); the scoring-scheme sensitivity of the muscle structural support is registered at §5.5 (scheme-conditional).

## Provenance

| Element | Artifact |
|---|---|
| Muscle per-bundle scores | results/m6_radar/encode4_maturity/func_scores.csv (36 bundles × 7 timepoints; per-nucleus aggregated to bundle level by the frozen kernel) |
| Muscle timepoint means / n | results/m6_radar/encode4_maturity/tp_means.csv (matches func_scores aggregation) |
| Muscle frozen verdict + CI | results/m6_radar/encode4_maturity/plateau_onset_point.csv (row Gastrocnemius: ΔBIC −12.90, break 0.833), plateau_onset_ci.csv (bootstrap median −9.43, pass 1.0, CI [0.833, 2.0]) |
| Liver per-sample scores | results/m6_radar/liver_dev/liver_dev_per_sample.csv (36 samples × 12 timepoints incl. GD17.5) |
| Liver timepoint means | results/m6_radar/liver_dev/liver_dev_tp_means.csv |
| Liver frozen CI | results/m6_radar/liver_dev/liver_dev_plateau_ci.csv (ΔBIC 85.94, boot 1.0, CI [0.0164, 0.4107], FPKM_rank_exploratory) |
| Display fit | least-squares one-break fit over the frozen interior grid, computed in the SI script for visualization only; annotated "display-only" on the figure. The delivered verdicts remain those of the frozen kernels (CI-only reporting discipline — no point estimate is delivered for the liver onset) |

**Display-fit note**: the display fits are computed in the SI script for visualization only and annotated "display-only" on the figure (as shown on the figure: muscle display break 0.903 months, display ΔBIC 16.2; liver display break 0.033 months, display ΔBIC 85.0). Both display breaks fall **inside the delivered intervals** ([0.833, ≤ 2.0] and [0.016, 0.411]) — consistent with, but not derived from, the frozen verdicts. The muscle display break (0.903, least-squares on bundle means) differs from the frozen kernel's grid point (0.833) because the display fit is not the frozen estimator; no delivered number derives from the display fits, and the liver delivery remains CI-only (no point estimate).
