# M9 wing-CI robustness pair (registered, executed once; 2026-12-17)

Simulated fifth-round review items M2b (full-domain breakpoint sensitivity) and M3 (animal-level
bootstrap). Both analyses reuse the frozen kernel's model form (y = a + b*min(x, c)) and criteria
(pass: dBIC <= -6 under the ENCODE4 sign convention) on the frozen artifacts
(results/m6_radar/encode4_maturity/func_scores.csv). No delivered verdict is re-adjudicated
(zero-callbacks discipline); results are reported as-is.

## D.6 Full-domain breakpoint sensitivity (muscle, Gastrocnemius)

- Sanity: full-data frozen-grid refit reproduces the frozen artifact (dBIC -12.90, break 0.833).
- Extended candidate grid (200 points over 0.333-17.999 months, same model/criteria):
  best break = 0.954 months, dBIC = -14.33 (supported).
- Break fixed at the last timepoint (18.0 months) degenerates to the linear fit (dBIC = 1.95), as
  expected: min(x, 18) = x on the data range.

Reading: the full-domain best breakpoint differs from -- see CSV (as-is finding) the frozen-grid result: the descending-to-plateau shape is not an artifact of the truncated candidate domain.

## D.7 Animal-level bootstrap (muscle)

- Unit: (rep, sex) animal = 9 Parse sublibraries; 4 draws with replacement per timepoint; B = 4000
  (the bulk-module preregistered resample count); frozen interior grid.
- dBIC <= -6 pass fraction: 0.9330 (median dBIC -10.91).
- Breakpoint percentiles: p2.5 0.833 / p50 0.833 / p97.5 2.000 months (width 1.167 months);
  fraction at the grid edges: lower 0.333 = 0.0000, upper 2.0 = 0.1407.

Reading: the animal-level CI is substantially wider than the nucleus-level interval, as expected at 4 animals/point; the delivered descriptive grade and the CI-only discipline already carry this limitation, and the bootstrap quantifies it.

Both results are sensitivity checks of the delivered verdicts, not re-adjudications; the descriptive
grade, the grid-censored one-sided delivery, and the scheme-conditionality (U1) all stand unchanged.
