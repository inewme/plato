# Threshold-sensitivity audit (post-review registered, executed once).
# Question (independent re-review M1b): do the structure verdicts depend on the
# frozen delta-BIC threshold (6), the delta_bio coefficient (10%), or the
# CI-width coefficient (0.6 x span)? No verdict/number in the paper is changed;
# this module only re-counts seats under alternative coefficient values.
#
# Inputs (all frozen artifacts):
#   results/m3_atlas_batch/atlas_structure_verdicts.csv   (bulk sign: pass >= +6)
#   results/m4_gtex/m4_gtex_verdicts.csv                  (bulk sign: pass >= +6)
#   results/m6_radar/encode4_maturity/plateau_onset_point.csv (kernel sign: pass <= -6)
#   results/m2_func_scrna_pilot/liver_scrna_loo_vs_deltabio.csv (row droplet/func)
#   results/m2_liver_bulk/loo_noise_vs_delta_bio.csv      (row M/func)
#   results/m6_radar/encode4_maturity/plateau_onset_ci.csv (muscle CI)
#   results/m6_radar/liver_dev/liver_dev_plateau_ci.csv
import csv, os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "m8_threshold_sensitivity")
os.makedirs(OUT, exist_ok=True)

def read_csv(p):
    with open(p, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

rows = []

# ---- 1. delta-BIC threshold sensitivity {4, 6, 8} ----
atlas = read_csv(os.path.join(ROOT, "results", "m3_atlas_batch", "atlas_structure_verdicts.csv"))
gtex = read_csv(os.path.join(ROOT, "results", "m4_gtex", "m4_gtex_verdicts.csv"))
enc4 = read_csv(os.path.join(ROOT, "results", "m6_radar", "encode4_maturity", "plateau_onset_point.csv"))

atlas_1 = [float(r["delta_bic_1brk"]) for r in atlas]
atlas_2 = [float(r["delta_bic_2brk"]) for r in atlas]
# pancreas F: numeric delta_bic_2brk = 6.8 but verdict_dual = monotonic via the
# registered segment-pattern rule (s2 = -674, tolerance 832) -- pattern
# adjudication is independent of the threshold, reported separately.
pancreas_f_2 = [float(r["delta_bic_2brk"]) for r in atlas if r["organ"] == "pancreas" and r["sex"] == "F"]
assert pancreas_f_2 == [6.8]
gtex_1 = [float(r["delta_bic_1brk"]) for r in gtex]
enc4_d = [float(r["dbic_2brk_vs_linear"]) for r in enc4]  # pass <= -threshold

for thr in (4.0, 6.0, 8.0):
    rows.append(["bulk_atlas_1brk (n=%d)" % len(atlas_1), thr, sum(1 for v in atlas_1 if v >= thr),
                 "pass >= +%g" % thr, "max non-liver value = %.1f" % max(v for v in atlas_1 if not (v >= 8.6 and abs(v - 8.6) < 1e-9)) if thr <= 8 else "",
                 ""])
    rows.append(["bulk_atlas_2brk (n=%d)" % len(atlas_2), thr, sum(1 for v in atlas_2 if v >= thr),
                 "pass >= +%g" % thr,
                 "numeric seats; pancreas-F (6.8) additionally excluded by segment-pattern rule at any threshold <= 6.8",
                 "post-rule seats: %d" % sum(1 for v in atlas_2 if v >= thr and not (abs(v - 6.8) < 1e-9))])
    rows.append(["gtex_1brk (n=%d)" % len(gtex_1), thr, sum(1 for v in gtex_1 if v >= thr),
                 "pass >= +%g" % thr, "max value = %.1f (skin)" % max(gtex_1), ""])
    rows.append(["encode4_maturity (n=%d)" % len(enc4_d), thr, sum(1 for v in enc4_d if v <= -thr),
                 "pass <= -%g (kernel sign)" % thr,
                 "gastrocnemius = -12.9 passes at all three; others: heart -2.45, cortex -0.34, hippocampus 1.36",
                 ""])

# ---- 2. delta_bio coefficient {5, 10, 15}% ----
sc = read_csv(os.path.join(ROOT, "results", "m2_func_scrna_pilot", "liver_scrna_loo_vs_deltabio.csv"))
bulk = read_csv(os.path.join(ROOT, "results", "m2_liver_bulk", "loo_noise_vs_delta_bio.csv"))
sc_noise = float([r for r in sc if r["platform"] == "droplet" and r["score"] == "func"][0]["delta_noise_max"])  # 114.7402
sc_span = float([r for r in sc if r["platform"] == "droplet" and r["score"] == "func"][0]["span_first_to_last"])  # 49.505
bulk_noise = float([r for r in bulk if r["sex"] == "M" and r["score"] == "func"][0]["delta_noise_mean"])  # 716.1272
bulk_span = float([r for r in bulk if r["sex"] == "M" and r["score"] == "func"][0]["score_span_first_to_last"])  # 1235.3247
for coef in (0.05, 0.10, 0.15):
    sc_dbio = coef * sc_span
    bulk_dbio = coef * bulk_span
    rows.append(["delta_bio_coef", coef * 100,
                 None,
                 "ratio = delta_noise / (coef x span)",
                 "single-cell: 114.74 / (%.1f%% x 49.505) = %.2fx ; bulk: 716.13 / (%.1f%% x 1235.32) = %.2fx"
                 % (coef * 100, sc_noise / sc_dbio, coef * 100, bulk_noise / bulk_dbio),
                 "verdict (noise >> bio) unchanged for every coefficient; ratio scales exactly inversely with the coefficient"])

# ---- 3. CI-width coefficient {0.6, 0.8} ----
mus = read_csv(os.path.join(ROOT, "results", "m6_radar", "encode4_maturity", "plateau_onset_ci.csv"))
mrow = [r for r in mus if r["tissue"] == "Gastrocnemius"][0]
m_lo, m_hi = float(mrow["break_ci_lo"]), float(mrow["break_ci_hi"])
m_span = 18.0 - 4.0 / 30.0  # fitted domain PND4 -> 18 mo in months = 17.867
liver = read_csv(os.path.join(ROOT, "results", "m6_radar", "liver_dev", "liver_dev_plateau_ci.csv"))
lrow = liver[0]
l_lo, l_hi = float(lrow["onset_ci_low_months"]), float(lrow["onset_ci_high_months"])
l_span_full = 2.0 + 17.5 / 30.0  # fitted domain GD17.5 -> D60 = 2.583 mo
l_span_post = 2.0                 # postnatal-only convention
for coef in (0.6, 0.8):
    rows.append(["ci_width_coef", coef, None, "ratio = CI width / fitted-domain span; inestimable if ratio > coef",
                 "muscle CI [%.3f, %.3f] w=%.3f / span %.3f = %.3f ; liver_dev CI [%.3f, %.3f] w=%.3f / span %.3f (GD17.5-D60) = %.3f (postnatal-only convention: %.3f)"
                 % (m_lo, m_hi, m_hi - m_lo, m_span, (m_hi - m_lo) / m_span,
                    l_lo, l_hi, l_hi - l_lo, l_span_full, (l_hi - l_lo) / l_span_full, (l_hi - l_lo) / l_span_post),
                 "both ratios far below 0.6 and 0.8 -> no CI flips to inestimable; verdicts unchanged"])
    rows.append(["ci_width_coef_bulk_liver_1brk", coef, None, "t-CI [4.5, 16.5] width 12.0 / x-span 1-21 mo = 20.0 = 0.600",
                 "flag too_wide (width > coef x span): False at 0.6 (12.0 = 0.6 x 20.0, not greater), False at 0.8",
                 "verdict unchanged"])

with open(os.path.join(OUT, "dbic_threshold_sensitivity.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["item", "coefficient_value", "seats_passing", "rule", "detail", "verdict_note"])
    w.writerows(rows)

print("rows:", len(rows))
for r in rows:
    print(r)
