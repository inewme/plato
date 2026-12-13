# Muscle plateau-onset CI: leave-one-animal-out robustness (post-review registered, executed once)

Independent re-review item M2. The preregistered ENCODE4 maturity kernel (dd82fc3) delivered the gastrocnemius plateau-onset CI [0.833, 2.0] months (ΔBIC −12.9, nucleus-level bootstrap B = 500, 100% pass fraction) from n = 2 animals × 2 sexes = 4 animals per timepoint (Parse bundles: 36 sublibrary bundles per timepoint, 9 per animal). Animal-level variance is not estimable at n = 2 and was flagged as such in the paper. This module stress-tests the verdict at the animal level: remove one animal (all 9 of its bundles) from one timepoint at a time, recompute that timepoint's bundle mean, and rerun the frozen plateau fit (grid = interior timepoints 0.333–2.0 months, linear-vs-plateau BIC identical to the kernel, pass ≤ −6). 7 timepoints × 4 animals = 28 refits.

Script: `notebooks/m8_threshold_sensitivity/muscle_animal_loo_v1.py` (executed 2026-12-13). Outputs: `muscle_animal_loo.csv` (28 rows), `muscle_animal_loo_summary.csv`.

## Sanity check

Full-data refit reproduces the frozen artifact exactly: ΔBIC = −12.90, break = 0.833 mo, plateau supported = True.

## Results (28 LOO refits)

| Statistic | Value |
|---|---|
| ΔBIC range | −15.33 … −10.34 |
| ΔBIC median | −12.88 |
| Pass fraction (ΔBIC ≤ −6) | **28/28 = 1.0** |
| Break positions observed | 0.833 mo (majority), 1.2 mo (minority of refits) |
| Refits with break inside the delivered CI [0.833, 2.0] | **28/28 = 1.0** |

Reading: the muscle verdict is robust to removing any single animal from any single timepoint — every refit keeps plateau support with a comfortable margin (worst case ΔBIC −10.34, still well beyond the −6 gate), and the breakpoint never leaves the delivered CI. The only movement is between the two adjacent grid points 0.833 → 1.2 months. In the direction of the delivered claim, LOO removals at the mature end (PND36/PNM02) push ΔBIC slightly more negative (down to −15.33); removals at the earliest points are the least favorable (−10.34), as expected.

## Information-ceiling caveat (unchanged)

With 4 animals per timepoint, an LOO refit still pools the remaining 3 animals at the perturbed point and untouched animals elsewhere; this is a sensitivity check of internal robustness, **not** an independent replication. The n = 2-animals-per-point descriptive-grade limitation stands as registered (§5.5, limitation 7), and animal-level resampling statistics remain unestimable at this design.
