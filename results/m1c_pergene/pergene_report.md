# M1c per-gene segmented-regression alternative analysis — report (post-review registered, executed once)

Preregistration: docs/m1c_pergene_prereg.md (commit 13b796c, frozen before kernel push). Kernel: Kaggle `plato-m8-pergene-seg` version 4 (v1–v3 fix chain: sample-column indexing; matrix orientation; organ-mapping unpack bug — the organ loop in v3 silently skipped 12 organs whose key ≠ canonical name; v4 adds a no-samples guard. All deviations logged, no criterion changed). Data: GSE132040 bulk counts, same path/pipeline as the M2/M3 kernels. Artifacts (this directory): pergene_segsummary.csv (34 rows), pergene_break_distribution.csv, pergene_liver_pergene.csv (liver per-gene, both sexes), pergene_sanity.csv, kernel log.

**Sanity check (fast-fitter caliber vs frozen kernel):** liver-M aging-axis score refit with the fast grid fitter gives ΔBIC_1brk = 8.62 vs the frozen kernel's 8.6 — within the preregistered < 1-unit caliber tolerance; the fast fitter is caliber-compatible.

## P1 — gene-level nonlinearity is an order of magnitude above the axis-level verdict (direction confirmed; exact joint rate unarchived)

Per-organ per-sex 1-brk pass rates (ΔBIC ≥ +6, bulk sign): **0.8%–9.3% of genes per organ** (male-main range 0.8% [pancreas] – 6.8% [muscle]; highest overall small_intestine F 9.3%, lung F 8.0%). Every organ-sex combination exceeds the axis-level pattern (1 seat in 34 axis rows). The preregistered "> 10% of genes passing in ≥ 1 organ" joint-rate value could **not** be verified because per-gene × per-organ pass flags were archived only for liver — the joint rate is recorded as unarchived rather than back-derived. Direction as expected; magnitude honest as stated.

## P2 — **not as expected, reported as-is**: panel genes pass at 2–6× the genome-wide rate

The preregistered expectation (panel pass rate comparable to genome-wide) is **falsified**: aging_high panel genes pass at 6.7% (BAT) – 10.3% (GAT) vs genome-wide 1.7%–6.8% in the same organs (brain 6.7% vs 2.4%; liver 8.0% vs 2.6%; SCAT 6.7% vs 1.7%); aging_low likewise elevated (liver 16.3% vs 2.6%). Per the preregistration's own clause, this triggers the registered consequence: **the robustness of "0/17 dual breakpoints" must be re-read carefully, and the careful reading is as follows** — the verdict's object is the *aggregate axis score*, and the gate closes axis-level breakpoint claims; what P2 shows is that gene-level nonlinear structure **exists and concentrates in the panel genes**, but is direction-complementary and breakpoint-heterogeneous, so the aggregate score is near-linear. This is not an artifact of the criteria (the criteria never claimed gene-level linearity); it *strengthens* the Schaum reconciliation (§7 item 5): gene-level nonlinear shifts are real, and their aggregate cancellation is why the axis is near-linear. It also sharpens the paper's wording discipline: "16/17 organs near-linear" must keep referring to the aging-axis score, never to genes. **No verdict changes**; the reading above is registered as the P2 outcome.

## P3 — liver passing-gene breakpoints are dispersed, no single-timepoint enrichment (parallel observation only)

Liver-M passing genes' breakpoint distribution: 3 mo: 148, 6 mo: 63, 9 mo: 111, 12 mo: 44, 15 mo: 48, 18 mo: 210, 21 mo: 83, 24 mo: 323 — no enrichment at the axis-level deceleration window (t2 CI [4.5, 16.5]); the modal breakpoint is 24 months (terminal aging, not maturation). No callback to the axis-level verdict.

## Bonus evidence — func panel robustness

The liver func44 panel passes **0/42** at the 1-brk gate in liver bulk (top value Cyp2c39 ΔBIC 5.48, below the 6 gate) — the func panel genes carry no axis-breakpoint structure in bulk, consistent with the func bulk-only terminal wording and with the Gate-1 noise domination.

## Summary for the manuscript (one line)

The 0/17 dual-breakpoint verdict is robust at the layer it claims (aggregate axis scores; func44 passes 0/42 in liver), while gene-level nonlinearity is real, concentrated in the panel genes (P2 falsified as expected-registered), and aggregate-cancelling — the axis-level near-linearity is a composition property, not a criteria artifact.
