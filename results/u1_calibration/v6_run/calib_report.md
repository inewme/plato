# U1 same-cohort scale-calibration sensitivity report (prereg sec 2-3 verbatim)

## Branch: **a_calibration_robust**

Scoring (v3, user-adjudicated 2026-12-16; prereg sec 2 formula was mathematically
degenerate - mean of panel-internal ranks 1..k is identically (k+1)/2, see prereg sec 6
deviation 2): DEPTH-NORMALIZED FRACTIONAL RANK - score = mean(midrank of detected panel
genes among ALL detected genes of the nucleus) / ndet - 0.5, NaN if detected panel < 5;
ties = midranks; log1p-CP10K; identical formula both sides. This is the frozen
enc4_maturity statistic normalized by ndet. Identical frozen panels both sides;
join plate|RT full key (Sex cross-validation 1.0000); PanSci brain WT ages 3/6/21
(v24 actual tiers).

g1 detection depth = CONTEXT ONLY (scheme-invariant data property; v24 FAIL stands; not a
branch criterion per prereg sec 3 S2).

## S1 ENCODE4 within-cohort (fractional rank vs frozen full-transcriptome ranks)

[{"tissue": "Cortex", "scoring": "fractional_rank", "dbic_full": -19.33, "break_full": 0.333, "plateau_supported": true, "bootstrap_pass_frac": 1.0, "boot_dbic_median": -19.19, "frozen_dbic": -0.34, "frozen_break": 1.2, "frozen_supported": false, "verdict_flip_vs_frozen": true}]

## S2 gates + joint fit

{"g1_detection_depth_context": {"pansci_median_ndet": 549.0, "threshold": 1500.0, "v24_verdict": "FAIL (scheme-invariant data property; context only - not a branch criterion)", "pass": false}, "g2_fractional_rank_occupancy": {"median_pansci_samplemeans": 0.005815203161845927, "median_enc4_bundlemeans": 0.03879595547914505, "abs_median_diff": 0.03298075231729912, "span": 0.07547133276239038, "pass": true}, "g3_seam_jump": {"v_enc4_2mo_panelrank": 0.04139289665701134, "v_pansci_3mo_panelrank": 0.006604606495319095, "seam_abs": 0.03478829016169224, "max_internal_step": 0.027927059517034135, "threshold_3x": 0.0837811785511024, "pass": true}}

Sensitivity-grade CI rules applied verbatim (strict > 0.6 on candidate domain, edge-touch
-> censored). Any verdict-changing consequence is a user-adjudication item, not executed
here (prereg sec 1).

## Result

{"branch": "a_calibration_robust", "g2_pass": true, "g3_pass": true, "dbic_full": 1.174377538324208, "break_full": 6.0, "joint_pass": false, "bootstrap_pass_frac": 0.0, "brk_ci_lo": 0.333, "brk_ci_hi": 6.0, "cand_span": 17.667, "ci_width_over_span": 0.32076753268806246, "touch_edge": true, "inestimable": true, "censored": true, "ci_grade": "n/a", "g1_context": {"pansci_median_ndet": 549.0, "threshold": 1500.0, "v24_verdict": "FAIL (scheme-invariant data property; context only - not a branch criterion)", "pass": false}, "pansci_by_age": {"3": 0.006604606495319095, "6": 0.007451866045337232, "21": 0.0038257737355486773}, "enc4_panelrank_tp_means": {"PND_04": 0.007917420702662119, "PND_10": 0.03584448021969625, "PND_14": 0.042885089958352704, "PND_25": 0.044785923191479275, "PND_36": 0.042329135217836926, "PNM_02": 0.04073213652840683, "PNM_18": 0.04139289665701134}, "sex_fits": {"Female": {"skipped": "insufficient pansci samples"}, "Male": {"skipped": "insufficient pansci samples"}}, "join": {"key": "plate|RT", "joined": 918396, "sex_agreement": 1.0}, "scoring": "depth-normalized fractional rank (frozen score / ndet), identical 16-gene synaptic panel both sides"}
