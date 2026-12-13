# Threshold / coefficient sensitivity of the frozen gates (post-review registered, executed once)

Independent re-review item M1b. Question: do the structure verdicts depend on the frozen coefficient choices — the ΔBIC threshold (6), the δ_bio coefficient (10% of span), and the CI-width coefficient (0.6 × span)? All inputs are frozen artifacts; nothing is refit. **No verdict or number in the paper is changed by this module** — it documents which verdicts are robust to the coefficient choices and which are not, as-is.

Script: `notebooks/m8_threshold_sensitivity/threshold_sensitivity_v1.py` (executed 2026-12-13). Numeric output: `dbic_threshold_sensitivity.csv` (this directory).

## 1. ΔBIC threshold {4, 6, 8}

| Module (n) | Threshold 4 | Threshold 6 (frozen) | Threshold 8 |
|---|---|---|---|
| Bulk atlas, 1-break (34 rows, pass ≥ +thr) | **1** (liver M, 8.6) | **1** (liver M) | **1** (liver M) |
| Bulk atlas, 2-break (34 rows, pass ≥ +thr, numeric) | **2** (pancreas F 6.8; liver M 5.2) | **1** numeric → **0** post-rule | **0** |
| GTEx, 1-break (13 tissues, pass ≥ +thr) | **1** (skin, 4.0) | **0** | **0** |
| ENCODE4 maturity (4 tissues, kernel sign, pass ≤ −thr) | **1** (Gastrocnemius, −12.9) | **1** (Gastrocnemius) | **1** (Gastrocnemius) |

Honest readings:

- **Bulk 1-break is robust**: liver M (8.6) is the only seat at every threshold in {4, 6, 8}; the next-highest 1-break value anywhere is SCAT M 3.2. The "single-turn 1/17" verdict does not hinge on the threshold being exactly 6.
- **Bulk 2-break is threshold-sensitive at the lower edge**: at threshold 4, two seats pass numerically. Pancreas F (6.8) carries the registered segment-pattern exclusion (middle slope s2 = −674, tolerance 832 — pattern adjudication independent of the threshold), but **liver M (ΔBIC_2brk = 5.2) would become a post-rule dual-breakpoint seat at threshold 4**. At the frozen 6 and at 8: 0 seats. This is exactly the behavior expected of a borderline statistic and is recorded as such — the 0/17 dual verdict is threshold-dependent in the range [4, 6) and robust at ≥ 6.
- **GTEx is threshold-sensitive at the lower edge**: skin (4.0) would pass at threshold 4 → "13/13 near-linear" holds at 6 and 8, not at 4. Recorded as-is.
- **ENCODE4 maturity is robust**: Gastrocnemius (−12.9) is the only passing tissue at all three thresholds; Heart (−2.45), Cortex (−0.34), Hippocampus (+1.36) never pass. The muscle plateau-onset verdict does not hinge on the threshold.

## 2. δ_bio coefficient {5%, 10% (frozen), 15%}

δ_bio = coefficient × |first→last age-mean span|; δ_noise is unchanged, so the noise/bio ratio scales exactly inversely with the coefficient.

| Coefficient | Single-cell ratio (114.74 / δ_bio) | Bulk ratio (716.13 / δ_bio) |
|---|---|---|
| 5% | 46.4× | 11.6× |
| 10% (frozen) | 23.2× | 5.80× |
| 15% | 15.4× | 3.86× |

Verdict "technical noise exceeds biological spread" (Gate 1) is unchanged for every coefficient — the ratio never approaches 1. The same holds a fortiori for the bulk-side max-δ_noise reading (2291.75): ratios would be 2–3× larger.

## 3. CI-width coefficient {0.6 (frozen), 0.8}

Rule: a bootstrap breakpoint CI whose width exceeds coefficient × fitted-domain span is inestimable.

| CI | Width / span | At 0.6 | At 0.8 |
|---|---|---|---|
| Muscle plateau onset [0.833, 2.0] mo | 1.167 / 17.867 = **0.065** | estimable | estimable (unchanged) |
| Liver-dev plateau onset [0.016, 0.411] mo | 0.394 / 2.583 (GD17.5–D60) = **0.153** (postnatal-only convention: 0.197) | estimable | estimable (unchanged) |
| Bulk liver M 1-break t-CI [4.5, 16.5] mo | 12.0 / 20.0 = **0.600** (exactly at the frozen boundary, not above) | not too_wide | not too_wide (0.600 < 0.800) |

No delivered CI flips to inestimable at either coefficient. (Separately registered: the muscle CI upper bound 2.0 coincides with the breakpoint-grid boundary — a design-imposed ceiling disclosed in §5.5, orthogonal to the width rule.)

## Summary

The frozen verdicts are robust to all three coefficient choices except at the lower ΔBIC edge (threshold 4): there, bulk dual-breakpoints gain a post-rule seat (liver M, 5.2) and GTEx gains one seat (skin, 4.0). At the frozen threshold and above, every count is unchanged. Gate 1 (noise ≫ bio) and the CI-width rule are robust across the whole tested range.
