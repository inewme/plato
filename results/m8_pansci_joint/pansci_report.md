# PanSci brain joint-curve execution report (prereg sections 2-3 verbatim)

## Branch: **a_incompatible**

Metadata source: merged h5ad obs (cell-level Age_group/Genotype/Gender) joined to GSE212606 annotation by **plate|RT full key** (v24: RT barcodes are reused across plates ~25x; RT-only join would mix plates; annotation Sex cross-validates the join, agreement 1.0000).

Scoring: full-transcriptome nuclear rank scores (enc4_maturity_v1 pipeline verbatim: ranks among ALL detected genes per nucleus, panel mean rank - (ndet+1)/2, NaN when panel detected <5); per-sample aggregation (prereg sec 3); merged + both-sex curves.

DEVIATIONS (criteria unchanged):
1. brain WT age tiers are 03/06/21_months (prereg expected 3/6/12/16/23 from the GEO series description); analysis executed on the actual tiers.
2. ENCODE4 bootstrap at sample level, not preregistered nuclear level (frozen artifact has per-sample means only).
3. detection depth from annotation Gene_count column.
4. gate 2 (panel rank occupancy) executed at per-sample-mean level - ENCODE4 nuclear-level distribution not in frozen artifact.
5. cortex subset indefinable: no brain-region label in merged obs (15 cols) nor GSE212606 annotation (17 cols); whole-brain reported (prereg sec 3 allows).

## Step 0 gates

{"g1_detection_depth": {"pansci_median_ndet": 549.0, "threshold": 1500.0, "pass": false}, "g2_panel_rank_occupancy": {"median_pansci_samplemeans": 269.9508485046962, "median_enc4_samplemeans": 526.2335, "abs_median_diff": 256.28265149530387, "span": 785.2679999999999, "pass": true, "note": "ENCODE4 nuclear-level distribution not in frozen artifact; unit-consistent comparison executed at per-sample-mean level (deviation logged)"}, "g3_seam_jump": {"v_enc4_2mo": 427.4697857142857, "v_pansci_3mo": 271.75554489873235, "seam_abs": 155.71424081555335, "pass": true}}

## Result

{"dbic_full": -4.850135755253717, "break_full": 3.0, "plateau_supported": false, "bootstrap_pass_frac": 0.16, "brk_ci_lo": 3.0, "brk_ci_hi": 3.0, "ci_width_over_span": 0.0, "touch_edge": false, "inestimable": false, "pansci_by_age": {"3": 271.75554489873235, "6": 296.2618494128944, "21": 251.8485639901381}, "enc4_frozen_means": {"PND_04": 451.95310714285716, "PND_10": 696.1722142857143, "PND_14": 632.2636785714286, "PND_25": 612.7842857142857, "PND_36": 356.01771428571425, "PNM_02": 427.4697857142857}, "sex_fits": {"F": {"dbic": -7.167604744642134, "break": 3.0, "pass": true, "pansci_by_age": {"3": 269.95500399439345, "6": 298.35931475625347, "21": 254.8410893346852}}, "M": {"dbic": -1.3571982473145567, "break": 3.0, "pass": false, "pansci_by_age": {"3": 273.15596560210713, "6": 294.9173203466385, "21": 248.79303811202163}}}, "join": {"key": "plate|RT", "joined": 918396, "sex_agreement": 1.0, "unique_RT_obs": 36703, "unique_pkey_obs": 918396}, "aggregation": {"unit": "PCR_sample_name", "n_samples": {"3": 192, "6": 192, "21": 192}}}
