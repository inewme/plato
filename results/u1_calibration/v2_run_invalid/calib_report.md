# U1 same-cohort scale-calibration sensitivity report (prereg sec 2-3 verbatim)

## Branch: **a_calibration_robust**

Scoring: panel-internal nuclear ranks (prereg sec 2) - among the k detected panel genes
per nucleus, rank log1p-CP10K values 1..k, score = mean(ranks) - (k+1)/2, NaN if k < 5.
Detection-depth invariant. Identical frozen panels both sides; join plate|RT full key
(Sex cross-validation 1.0000); PanSci brain WT ages 3/6/21 (v24 actual tiers).

g1 detection depth = CONTEXT ONLY (scheme-invariant data property; v24 FAIL stands; not a
branch criterion per prereg sec 3 S2).

## S1 ENCODE4 within-cohort (panel-internal vs frozen full-transcriptome ranks)

[{"tissue": "Gastrocnemius", "scoring": "panel_internal_rank", "dbic_full": 1.95, "break_full": 0.333, "plateau_supported": false, "bootstrap_pass_frac": 0.0, "boot_dbic_median": 1.95, "frozen_dbic": -12.9, "frozen_break": 0.833, "frozen_supported": true, "verdict_flip_vs_frozen": true}, {"tissue": "Cortex", "scoring": "panel_internal_rank", "dbic_full": 1.95, "break_full": 0.333, "plateau_supported": false, "bootstrap_pass_frac": 0.0, "boot_dbic_median": 1.95, "frozen_dbic": -0.34, "frozen_break": 1.2, "frozen_supported": false, "verdict_flip_vs_frozen": false}, {"tissue": "Hippocampus", "scoring": "panel_internal_rank", "dbic_full": 1.79, "break_full": 0.467, "plateau_supported": false, "bootstrap_pass_frac": 0.0, "boot_dbic_median": 1.79, "frozen_dbic": 1.36, "frozen_break": 0.467, "frozen_supported": false, "verdict_flip_vs_frozen": false}]

## S2 gates + joint fit

{"g1_detection_depth_context": {"pansci_median_ndet": 549.0, "threshold": 1500.0, "v24_verdict": "FAIL (scheme-invariant data property; context only - not a branch criterion)", "pass": false}, "g2_panel_internal_occupancy": {"median_pansci_samplemeans": 0.0, "median_enc4_bundlemeans": 0.0, "abs_median_diff": 0.0, "span": 0.0, "pass": true}, "g3_seam_jump": {"v_enc4_2mo_panelrank": 0.0, "v_pansci_3mo_panelrank": 0.0, "seam_abs": 0.0, "max_internal_step": 0.0, "threshold_3x": 0.0, "pass": true}}

Sensitivity-grade CI rules applied verbatim (strict > 0.6 on candidate domain, edge-touch
-> censored). Any verdict-changing consequence is a user-adjudication item, not executed
here (prereg sec 1).

## Result

{"branch": "a_calibration_robust", "g2_pass": true, "g3_pass": true, "dbic_full": 2.302585092994093, "break_full": 0.333, "joint_pass": false, "bootstrap_pass_frac": 0.0, "brk_ci_lo": 0.333, "brk_ci_hi": 0.333, "cand_span": 17.667, "ci_width_over_span": 0.0, "touch_edge": true, "inestimable": true, "censored": true, "ci_grade": "n/a", "g1_context": {"pansci_median_ndet": 549.0, "threshold": 1500.0, "v24_verdict": "FAIL (scheme-invariant data property; context only - not a branch criterion)", "pass": false}, "pansci_by_age": {"3": 0.0, "6": 0.0, "21": 0.0}, "enc4_panelrank_tp_means": {"PND_04": 0.0, "PND_10": 0.0, "PND_14": 0.0, "PND_25": 0.0, "PND_36": 0.0, "PNM_02": 0.0, "PNM_18": 0.0}, "sex_fits": {"Female": {"skipped": "insufficient pansci samples"}, "Male": {"skipped": "insufficient pansci samples"}}, "join": {"key": "plate|RT", "joined": 918396, "sex_agreement": 1.0}, "scoring": "panel-internal nuclear ranks, identical 16-gene synaptic panel both sides"}
