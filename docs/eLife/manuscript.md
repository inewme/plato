# A first-generation localization of the maturation-completion point: mouse ≈ 2 months, human 18–20 years, and the post-pubertal maturation tail — with a preregistered audit of why public data reach only literature-anchored precision

**Running head**: First-generation localization of the maturation-completion point

**Keywords**: maturation plateau; aging axis; preregistration; breakpoint analysis; functional gene panel; conservative band; post-pubertal tail; transcriptomic audit

---

## Abstract

Whether the transcriptomic aging axis is structured as a "develop–plateau–decline" trajectory — and hence whether a *maturity-completion point* can be located on it — has direct consequences for reprogramming-dose control, where overshooting the youthful state is a practical hazard. We deliver a **first-generation localization** of the completion point, defined as the *last function to mature*: **mouse ≈ 2 months** (conservative band 1.4–2 months) and **human ≈ 18–20 years** (conservative band to 25 years). The localization is literature-anchored and cross-checked by two wing-level, tissue-resolved measured confidence intervals — the first plateau-onset intervals measured under our locked criteria on public data: gastrocnemius CI [0.833, 2.0] months (ENCODE4 postnatal snRNA; descriptive grade) and liver func-panel CI [0.016, 0.411] months (GSE58827; exploratory, FPKM-based) — both lying below and direction-consistent with the ≈2-month anchor, and by a cortex direction check (synaptic panel still rising at 2 months; early-window slope CI [80, 121] per month, excluding 0). A preregistered audit then quantifies why public data cannot do better than literature-anchored precision, via four closing gates (signal-to-noise: biological spread 23× below technical noise; structure: dual breakpoints in 0/17 organs; explanation: inestimable; human design: no anchor below 20 years) and five full-web sweeps under frozen gates, in which no functional-measurement density at 4–6 months was identified. Constructive outputs: the three-layer anchor structure; the post-pubertal maturation tail W (completion point − sexual maturation), a cross-species testable observable occupying 0.7–12% of lifespan in four species with a prefrontal/executive terminal function in every case; a cell-type-resolved composition evidence pair; and a minimal dual-marker future-data specification designed to pin the unidentifiable maturation share and convert conditional intervals into true intervals.

---

## 1. Framework and preregistration

### 1.1 The question and why it matters

Reprogramming and rejuvenation interventions need a target coordinate: the age at which the organism is *fully mature but not yet aging* — the maturity-completion point. Dosing a partial reprogramming regimen before maturation completes, or calibrating "youthfulness" against an endpoint that is actually a pubertal milestone, are practical failure modes. The actionable version of this question is whether the transcriptomic aging axis — the composite score of age-regulated genes — exhibits a reach-plateau-decline structure whose plateau onset can be located on public data.

### 1.2 Three contributions (adjudicated)

This paper makes three contributions, ordered from method to biology:

1. **A preregistered criterion framework** (methods). Segmented-regression model comparison at ΔBIC ≥ 6; bootstrap breakpoint CIs with n = 4000 resamples and a success-rate requirement ≥ 0.6; a strict **CI-only reporting discipline** (no point estimates are reported without an interval); a one-shot validation-replay design (each validation dataset analyzed once, pre-specified, no iterative tuning); and a four-branch discriminator for the maturation-versus-aging attribution. All criteria were frozen in commits **before** any batch was run (commit chain 36fcdcf → 2578ed1), and every deviation or expectation mismatch is recorded as such, never retrofitted.

2. **A non-locatability audit with quantified gates** (the precision-boundary argument). Four gates — signal-to-noise, structure, explanation, and human-side design — are each quantified on public data (Section 3–5), closing curve-level direct measurement under locked criteria. The audit is *not* the paper's conclusion; it is the argument that fixes the precision the first-generation localization can honestly claim, and hence the width of the conservative band.

3. **A composition-effect evidence pair** (corrected wording, see §3.1): pooled hepatocyte functional scores are flat across 1–21 months (4383–4956), while Kupffer-cell scores fall from 23 to −2069 (by 30 months) and NK-cell scores from −506 to −1455 (by 18 months). The aging-func signal is **cell-type-specific**, and at the bulk-organ level (GSE132040 tissue libraries) the functional score shows no net change — it oscillates around ~12,000 (12806 → 10986 → 14300 → 10177 → 14041 at 1/6/12/18/27 months) because the dominant flat hepatocyte signal and composition drift **mask** the cell-type-level decline. "Bulk signals are composition-dominated" is maintained as the corrected conclusion; the mechanism wording follows the v1.2 erratum (from "driven by drift" to "masked by the dominant signal"), cross-validated by the independent axis2 SVZ composition-flip result (axis2: the project's predecessor study, whose SVZ composition-flip analysis first established the composition-domination lesson).

### 1.3 The "found ≠ measured" discipline

Throughout, two phrases are kept strictly apart. **"Found"**: the first-generation localization — a literature-anchored completion point, cross-checked by two wing-level measured CIs, carried by a conservative band. **"Not measured"**: curve-level direct estimation of the completion point under the locked criteria; this is what the four gates close, and what the future-data specification (Section 6) is designed to open. We never write "the completion point was located in public data"; we write "the completion point is localized to ≈ 2 months (first generation), and public data under locked criteria can only reach literature-anchored precision, for the four quantified reasons given".

### 1.4 Preregistration chain

M2 methodology registration (frozen §1/§2) → M3 preregistration (two competing explanations, four-branch discriminator, covariate table committed before batch) → M5 preregistered prediction lock (split_lock) → M6 measurement preregistrations (ENCODE4 maturity dd82fc3; health-score a94fe8d/a1b1062) → five full-web radar sweeps (R1–R5: systematic web-scale candidate-dataset search rounds under frozen acceptance gates). Every preregistration document is in the commit chain listed in Section 8.

### 2.1 Scoring pipeline and inference primitives (frozen)

All primitives were frozen before batch execution and shared via a versioned utility kernel (plato-plateau-assets), so that every downstream analysis executes identical code.

**Normalization and scoring.** Counts are normalized per sample to counts-per-10K (CP10K), log1p-transformed, and scored with a singscore-type rank statistic: gene-set membership is mapped to within-sample ranks, and ranks are centered by the library's detection level, (ndet + 1)/2. Rank centering makes scores comparable across libraries whose detected-gene counts differ — essential when joining modalities — though Section 5.5 documents its limits across bulk versus single-cell regimes. Two panel families are used: (i) the functional (func) panel — 44 hepatic-type FUNCTIONAL_MARKERS genes plus a 16-gene synaptic subset for brain; (ii) the aging-axis sets — aging_high and aging_low, 300 genes each (axis2-locked: frozen in the predecessor axis2 project and carried over unchanged). Human matching is by case-folded symbol (aging_high 267/300, aging_low 238/300).

**Segmented regression and its gates.** Trajectories are fitted with one- and two-breakpoint segmented regressions; a structure is called only at **ΔBIC ≥ 6** against the null (linear) fit. *Sign convention, disclosed once and applicable throughout*: in the bulk modules (M2–M4) ΔBIC is reported as BIC(linear null) − BIC(structured), so a pass is a **positive** ΔBIC (liver ΔBIC 8.6); the ENCODE4 measurement kernel (preregistration dd82fc3) reports the same improvement with the **opposite sign**, BIC(structured) − BIC(linear), so its pass is negative (gastrocnemius ΔBIC −12.9). Both thresholds demand the identical 6-unit BIC improvement of the structured fit over the linear null. Breakpoint uncertainty uses **bootstrap resampling (n = 4000)** with a success-rate requirement ≥ 0.6; the **CI-only discipline** forbids reporting a point estimate without a passing interval, and a CI is declared inestimable if its width exceeds 0.6 × the age-span or if it touches the domain edge. Every measurement requires **≥ 3 biological replicates per age point**; datasets with n = 2 remain descriptive-grade by rule.

**The four-branch discriminator.** For attributing an observed axis structure to maturation versus aging, the preregistered branches are: maturation-share only / aging-velocity only / both / inestimable — with the inestimable branch mandatory when fewer than 6 usable organs carry the required structure. The conditional-interval machinery (α mapping, §5.3) belongs to the same frozen block.

**One-shot replay.** Validation datasets are analyzed exactly once under pre-specified predicted outcomes; iteration, tuning, and repair are forbidden by design. Verdicts use the registered vocabulary (p1_tissue_pass_celltype_not_executable / expected_outcome_confirmed / seat_vacant_by_default), so that even null outcomes have a name and an archive.

---

## 2. Data

**Discovery set (mouse bulk).** GSE132040 (Schaum et al. 2020), the bulk companion of the Tabula Muris Senis atlas: 17 organs × 10 age points (1, 3, 6, 9, 12, 15, 18, 21, 24, 27 months), males as the main-inference stratum (n = 4 per age; females n = 2 per age for 1–21 months, descriptive only). Scoring: singscore-type rank scores with aging_high/aging_low gene sets of 300 genes each (axis2-locked). Functional scoring uses a 44-gene hepatic-type FUNCTIONAL_MARKERS panel plus a 16-gene synaptic subset, scored as CP10K → log1p → within-sample rank centering by detection level ((ndet+1)/2). The rank-centering step makes scores comparable across libraries with different detection depths, which is essential for cross-modality work — and, as Section 5.3 shows, still insufficient across bulk-versus-single-cell regimes.

**Validation sets (mouse, one-shot replay).** GSE132901 (Calico; kidney/lung/spleen, 7–8 vs 22–23 months, 10x) and Tabula Sapiens v2 (human cross-sectional atlas). HCALA held no eligible seat (registered as seat_vacant_by_default — no eligible dataset existed, so the validation seat was empty by design). The replay was executed exactly once under pre-specified predictions; its outcomes are reported in Section 4 without post-hoc adjustment.

**Human set.** GTEx v8 open-access bulk RNA-seq, 13-tissue panel matched to the mouse organs (bone/marrow have no seat), 838-donor denomination; gene sets matched by case-folding (aging_high 267/300, aging_low 238/300). Adult age axis 24.5–74.5 years in 10-year bins — by design without any anchor below 20 years.

**Measured-intercheck set (added at M6 close-out).** ENCODE4 mouse postnatal time course (snRNA, Parse; 4 tissues × PND4/10/14/25/36/2 months/18 months); GSE58827 postnatal liver development (12 age points, GD17.5 → D60, FPKM); GSE212336 (Hahn et al., Cell 2023; 15 brain regions × 7 ages, bulk) used for the scale-attribution triangle; PanSci (GSE247719; 3–23 months) used for the cross-cohort joint curve. Five rounds of full-web sweeps (R1–R5, results/m6_radar/) govern what entered this set: candidate datasets were accepted only if they could serve the frozen goals (functionally measurable density in the 2–6-month window, or a human 18–25-year anchor) without changing any criterion.

**Evidence-grade downgrade statement.** The discovery set has no independent discovery-side replication; all replication claims are carried by the one-shot validation replay, and the evidence grade is downgraded one level accordingly. Everything labelled exploratory (liver deceleration; the liver-dev CI; the tail-length cross-species pattern) is labelled so in every occurrence.

---

## 3. Result I — where the precision limit comes from: structure audit (gates 1 and 2)

**Axis-level structure.** Across the 17 male bulk aging axes, dual breakpoints are supported in **0/17 organs** (ΔBIC_2brk mostly negative). A single breakpoint passes ΔBIC ≥ 6 in exactly one organ, liver (ΔBIC1 = 8.6; t-CI [4.5, 16.5] months overlapping the bootstrap HPD [4.5, 13.5]; slope ratio 0.396 = deceleration). The remaining 16 organs are near-linear.

**Gate 1 — signal-to-noise.** On the functional-panel dimension, the biological spread between adjacent biological replicates δ_bio = 4.95 against a technical noise scale δ_noise = 114.7 — a 23× excess of noise over signal. Breakpoint estimation on this dimension has no valid premise (M2 pilot: No-Go, registered before any M3 batch). *Definitions and provenance* (Appendix C, row 1): both quantities are computed on the single-cell droplet pseudobulk func score of the M2 pilot (rank-centered units; results/m2_func_scrna_pilot/liver_scrna_loo_vs_deltabio.csv, row 2) — δ_noise = the maximum over age points of the leave-one-out SD of the age-level mean (only the 3-month point carries n = 3), and δ_bio = 10% of the first-to-last age span (1→21 months, span 49.5). The same gate fails on the bulk side too (results/m2_liver_bulk/loo_noise_vs_delta_bio.csv, row M/func: δ_noise 716.1 vs δ_bio 123.5), so "noise above the δ_bio threshold" holds on both structures; the two number pairs differ in scale because they are computed on different data structures (single-cell pseudobulk span ≈ 50 vs bulk ≈ 1,235 rank units), not because either was normalized differently. The same func dimension still supports the descriptive composition pair (§1.2, §3.1): Kupffer/NK compartment declines are large, monotonic, cell-type-specific trend statements — they are not breakpoint claims, and the gate closes only breakpoint estimation.

**Gate 2 — structure attribution.** With dual breakpoints absent everywhere and the single candidate organ (liver) absent from the locked validation sets, the one structural lead cannot be confirmed under the replay design. The liver deceleration is therefore **downgraded**: "an organ-specific observation awaiting future data", exploratory grade — it is the sole survivor among 17 organs (a multiple-testing posture) and unverified. The Nikopoulou endpoint check (2 young vs 2 old hepatocytes, Smart-seq3) is cited as background only. *Power qualification (M7 simulation; Appendix C row 11, results/m7_power_sim/)*: under the n = 4/age, 10-age design with residual-bootstrap injection, a one-breakpoint structure whose terminal deviation is below ≈ 4× the organ's own residual SD has detection probability < 80% in **every** organ (power at 2σ: 0.19–0.33; two-breakpoint bumps: MDE ≈ 3σ). In rank units 4σ ≈ 1,300–3,200 — the same order as each axis's full-age span. The 0/17 dual-breakpoint and 1/17 single-breakpoint counts are therefore **bounded negatives**: only deviations comparable to a large fraction of the axis's own span could have passed the frozen gate, and the liver ΔBIC = 8.6 sits precisely in that large-effect region.

**Formal (descriptive) finding.** Pooled hepatocyte func is flat across 1–21 months; Kupffer and NK compartments decline sharply and specifically; bulk func shows no net change (see §1.2 item 3 for corrected wording and the erratum below).

### 3.1 Erratum note (v1.2; recorded under the as-is discipline)

An earlier draft (including the original M3 report) stated "hepatocytes flat while bulk func falls sharply (δ_bio span 3879.6)". A line-by-line archival audit showed that 3879.6 is the δ_bio span of the *aging axis* (results/m2_liver_bulk/loo_noise_vs_delta_bio.csv, row 5, M/aging), not of func; and M2's deviation log #10 records the bulk func trajectory as oscillating around ~12,000 with no monotonic trend. The original sentence is not reproducible from any archived output — a cross-report transcription error. Corrected conclusion: "cell-type-level func decline is compartment-specific (Kupffer, NK) + hepatocytes flat + no net change at bulk level (masked by the dominant signal)". The composition-domination theme stands; the mechanism direction is corrected. This erratum is registered as-is; the original M3 report carries an erratum banner rather than silent revision.

---

## 4. Result II — one-shot validation replay (preregistered)

**Calico set (GSE132901), tissue level: PASS 3/3.** Registered predictions of old>young axis movement held in all three tissues (kidney −116 → 262; lung 344 → 466; spleen −157 → 223; RAW.tar canonical processing). This is the only replication-grade evidence in the paper and it covers the aging-axis direction, not the completion point.

**Calico set, cell-type level: not executable.** The GCS animal column is biologically inconsistent (animals ID1/ID3 appear in two age groups), voiding cluster-level results; the sample-to-animal barcode join is biased (join rates 0.03–0.90). Recorded as-is; no repair attempts were run, because the replay design forbids iteration.

**Tabula Sapiens v2: expected outcomes confirmed.** P1 (tissue-level) confirmed as predictably inestimable: kidney has 1 donor; lung 3 levels; liver/spleen monotonic with no usable curvature. P2 (single-donor contrasts): liver has exactly one donor on each side (15,343 vs 17,890 nuclei) with a reversed func direction and no verdict power.

**HCALA: seat vacant by default** (registered term seat_vacant_by_default, defined in §2: the seat remained empty because no eligible dataset existed).

The replay's verdict vocabulary — p1_tissue_pass_celltype_not_executable / expected_outcome_confirmed / seat_vacant_by_default — is part of the frozen framework, designed so that even "nothing happened" outcomes have a registered name.

---

## 5. Result III — gates 3 and 4, the first-generation anchors, and the two wing-level measured CIs

### 5.1 Gate 3 — explanation discrimination is inestimable

The four-branch discriminator (maturation-share vs aging-velocity vs both vs inestimable) hits **"inestimable"**: the number of usable organs (1) is below the preregistered requirement (6). The completion-point interpretation and the aging-velocity interpretation therefore co-exist on public data; nothing in the bulk axes adjudicates between them.

### 5.2 Gate 4 — the human side is inestimable by design

GTEx v8, 13 tissues, adult axes 24.5–74.5 years (10-year bins): **13/13 near-linear** (ΔBIC_1brk < 6 everywhere) — no breakpoint candidates. *Power qualification (M7 simulation)*: the per-sample GTEx design (large n per bin) has substantially higher power than the mouse side — minimum detectable terminal deviations 1.5–3× residual SD across tissues (median 2σ; two-breakpoint bumps 1–1.5σ) — but the near-linear verdict is likewise a **bounded negative**: at the low-power end (kidney, liver, brain, small intestine, spleen), 2σ knee structures have detection probability 0.46–0.76. The maturity-completion point is inestimable *by design*: the axis starts at 24.5 years (no anchor below 20), and the bins are too coarse. Human liver is the only tissue with a negative trend approaching significance (males ρ = −0.152, p = 0.055, exploratory), echoing the mouse liver as the only structural outlier.

### 5.3 The α conditional mapping (registered P3)

The maturation-share α is unidentifiable from a single equation with two unknowns. The conditional table therefore presents interval-movement *trends* across α tiers rather than bare numbers: as α moves from 0 to 1, the implied aging onset shifts monotonically rightward and converges to A* (the completion point). The α = 0 column is a **reductio demonstration, not an estimate** (and is forbidden from citation as one): it implies pre-birth aging onsets for most organs (brain endpoint value −717 months; spleen −222 months) — i.e., the pure-aging reading is absurd, which is precisely its demonstrative content. The conclusion: conditional intervals cannot converge into a true interval on public data.

### 5.4 The first-generation localization: three-layer anchor structure

The completion point is defined as **the last function to mature** (adjudicated reading 2 of 2 candidate readings; the sexual-maturity reading is retained as a landmark, not as the definition — see below). Under the preregistered endpoint set (registered endpoints + prefrontal/executive function), the localization is:

- **Completion point (the primary definition — "the point").** Mouse ≈ **2 months**; human ≈ **18–20 years**. This is the single answer to "where is the point".
- **Conservative band (the carrier of the interval concept).** Mouse **[1.4, 2] months**; human **[18, 25] years** (upper end from the structural-maturity reading; lower end from endpoint windows and strain variation). All residual uncertainty is collected here: a point without a band is an overclaim. The band narrows only as the endpoint set expands or dual-marker data arrive.
- **Sexual maturity (a landmark, not the completion point).** Measurable, cross-species-homologous: mouse 0.9–1.4 months (vaginal opening P29.1 ± 2.4, first estrus P41 ± 2, balanopreputial separation P36.5 ± 1.1; peri-pubertal windows 28–40 d female / 30–40 d male); human 14–18 years (Tanner V; skeletal maturity ~17). It is cited only as a **lower-bound landmark** located before the completion point; in every checked scenario it precedes completion (deviations concentrate in brain).

Why the "last function" reading is the correct one: (i) logical consistency — a composite func score cannot be flat while any component still rises, so the plateau onset is mathematically the supremum of component maturation times; the puberty reading would fold a still-rising tail into the plateau, which is definitionally self-contradictory; (ii) empirical discrimination — the two readings diverge exactly and only in brain (mouse: puberty P28–42 vs prefrontal adolescent rewiring to ~P60; human: puberty 14–18 vs executive function reaching adult levels 18–20); (iii) internal consistency — the mouse liver deceleration CI [4.5, 16.5] months (exploratory grade, §3) lies above the 2-month completion point (the plateau precedes the measurable deceleration; the order relation holds, at exploratory grade), and COV_A brain = 3.0 months is the same order as P60 ≈ 2 months.

**The organ-level endpoint set (all physiological or behavioral direct measurements, preregistered).** The terminal mouse endpoint is prefrontal adolescent rewiring to ~P60 (Neuron 2024). The interior mouse endpoints: hepatic CYP activity PND 15–25 with mRNA PND 20–30 (Hart et al. 2009 — three expression patterns of P450 genes during liver maturation); serum albumin reaching adult levels by PND 21–35 (reference-values study, JAALAS 2009); visual function (optomotor) PND 24–31 (Prusky et al. 2004; environmental enrichment accelerates adult-level acuity to P31 — Sale et al.). The terminal human endpoint is the canonical executive-function trajectory reaching adult levels at 18–20 years (Nat Commun 2023); the interior human endpoints include hepatic CYP3A4 ontogeny reaching adult activity in the adolescent window (Lacroix et al. 1997 via the de Wildt review) and pediatric hemostasis factors maturing ~6 months (Andrew normative data via the McGill review). Every endpoint is an independent physiological measurement; none derives from this paper's transcriptomic data — the non-circularity answer to the "cherry-picked endpoint set" attack (Appendix A, R3).

**Endpoint-set dependence, stated not hidden** (leave-one-endpoint-out sensitivity): T* is redundant against all interior endpoints (removing any non-terminal endpoint leaves T* unchanged) and uniquely sensitive to the terminal endpoint: removing mouse prefrontal collapse the completion point to 1.17 months; removing human executive function collapses it to 12 years. The completion point is a functional of the preregistered endpoint set — this dependence is the direct evidence for why the endpoint set must be preregistered, and it is exposed rather than concealed.

### 5.5 Two wing-level measured CIs — the first transcriptome-level cross-checks of the anchor

These are the measurement deliverables of the M6 close-out: two peripheral tissues where public data *do* satisfy the locked criteria, yielding two measured plateau-onset intervals — the first under our locked criteria — against which the literature-anchored completion point can be cross-checked.

**Muscle (ENCODE4 postnatal snRNA, gastrocnemius).** Plateau onset CI **[0.833, 2.0] months** (ΔBIC −12.9; bootstrap support 100%; CI-only discipline, no point estimate). The shape is **descending-to-plateau**: the adult-muscle-fiber panel genes are already highly expressed in the perinatal window, so the curve falls to its adult level rather than rising to it — the opposite direction from the liver/brain panels, recorded as a panel-design lesson. With n = 2 animals per point (the ENCODE4 design), all conclusions are descriptive-grade; animal-level variance is not estimable.

**Liver (GSE58827; 12 age points, GD17.5 → D60).** Func plateau onset CI **[0.016, 0.411] months** (roughly postnatal days 0.5–12). CI not touching the domain edge; width 0.39 months < 0.6 × the 2.04-month span → "estimable". The processed data are FPKM-only (no counts): the rank-score pipeline is invariant to monotonic transformations applied uniformly within a sample and executes directly; FPKM's per-gene length normalization is *not* such a transformation — it reshuffles between-gene rank orderings relative to the CP10K+log1p pipeline — so this result is **exploratory, without independent verification**. The CI lands *earlier* than the preregistered 0.5–1.2-month literature band (registered deviation label E2_early — the measured CI lies earlier than the preregistered band — recorded as such): within the literature band the func score sits on a peak plateau (7093 → 6460, a ≤ 9% relative decline across 0.5–1.2 months), so the finding is **not in conflict** with the first-generation anchor — func remains on a high plateau at 2 months (D60).

**Brain (direction cross-check + the cross-modal scale lesson).** The ENCODE4 cortical synaptic panel rises in the early postnatal window (PND4–PND25 monthly slope +157; bootstrap 95% CI [80, 121] per month, excluding 0 — the point estimate uses bundle-level unweighted means while the CI uses nucleus-pooled resampling, which places the point estimate above its own CI; an aggregation-scheme mismatch recorded as such) and is still rising at 2 months after the PND36 trough (nucleus-pooled means 403 → 469 → 596 from PND36 through 2 months to 18 months) — direction-consistent with the ≈ 2-month (latest-tissue) completion anchor, while the non-monotonic shape (PND10 peak, PND36 trough) keeps the brain-side plateau-onset interval inestimable (E3: 0/2 estimable). A cross-cohort joint curve as executed (ENCODE4 PND4–2 months + TMS FACS brain at 3/18/24 months, 9 points; the BrainAgingSpatialAtlas exited — a two-point design only — and the PFC P84 cross-check exited raw-only; PanSci, registered at R3 as an executable candidate with brain points at 3/6/12/16/23 months, was not loaded in the executed run) fails plateau support (point-fit ΔBIC = 2.28 < 6), blocked by a **2→3-month +81% inter-cohort jump** (ENCODE4 sn @2 m = 469 → TMS FACS @3 m = 851) that no biological reading rescues: the preregistered attribution bands ([450, 550] / [700, 900] / (550, 700)) are all violated by the Hahn bulk @3-month value (7106). The structural cause (an explanatory note, not a criterion change): rank-centering baselines sit at different detection regimes — bulk libraries detect ~20,000 genes (center ~10,000) versus 3–8 thousand in nuclei/cells (center ~1,500–4,000) — so the same synaptic panel occupies systematically higher rank positions in bulk. The triangle has no solution under this pipeline combination; the attribution question (TMS-FACS-specific offset vs real rise) stays **undecidable**, and the completion-point ∈ (3, 6] months hypothesis is neither supported nor refuted. Two further as-recorded expectation mismatches: the TMS 18→24-month slow decline is *not* corroborated by Hahn bulk cortex (−8.7% vs +2.0% — opposite directions; rank scores are relative quantities, so bulk inflammation up-regulation can mask absolute synaptic decline); and the hepatic FUNCTIONAL_MARKERS panel is *not applicable* to brain maturity (hepatic genes are low-expression background in brain; the @3-month cortical score of −3833 ± 608 is a rank-position artifact, not a brain functional measure — detection is not the failure mode, construct validity is).

**Convergence statement (dual-source convergence at ≈ 2 months).** Direction cross-check (the cortical synaptic panel still rising at 2 months after the PND36 trough → brain completes latest, ≈ 2 months) + two wing-level measured CIs (muscle ceiling 2.0 months; liver wholly before 2 months) + the literature anchor all point the same way. The completion point ≈ 2 months thereby acquires its **first transcriptome-level measured cross-check under the locked criteria**. What it does *not* yet have is a brain-side CI: the wing CIs belong to peripheral tissues and do not substitute for the brain completion-point definition; brain-side CI remains the specification experiment's deliverable.

### 5.6 Health re-coding (descriptive; preregistered beforehand)

health = func − λ·inflammation (24-gene SASP/inflammation core with zero gene overlap with the func set; λ = 1 main setting). All four registered expectations hit: 14/17 organs decline with age (6 significant; kidney p < 1e-6 strongest); the inflammation share of the decline has median 62%; breakpoints 0 seats (consistent with the four gates); WBC is the single significant *rising* exception (composition-dominated — a third instance of the composition theme). Placed beside the literature physiological-vitality anchor (grip strength declines from 15–20 months, peak-then-decline shape): **physiological vitality has a peak; transcriptomic health does not** — itself motivating evidence for the dual-marker specification, and func − λ·inflammation is the first-draft "vitality endpoint" for that experiment.

### 5.7 The post-pubertal maturation tail W — a testable positive observable

The distance between the two anchors defines the **post-pubertal maturation tail**: W = completion point − sexual maturity. **Mouse W = 18–32 days** (maturity band P28–42 vs completion ~P60); **human W = 0–6 years** (typically 2–6; up to 11 years under the structural-maturity conservative band; the band's lower end at 0 corresponds to "puberty = completion", the degenerate case, retained honestly).

**Four-species extension** (physiological/behavioral direct measurements only — no omics proxies; evidence-graded per species). **Rat**: sexual maturity P32–48 (vaginal opening P32–36; balanopreputial separation P42–48); completion — working memory at adult level ~P50 with mPFC reorganization spanning P49–P60 (young-adulthood band) → **W = 2–18 days (0.07–0.6 months)**; lifespan ~30 months → W/lifespan **0.7–2%**. **Dog**: puberty 6–9 months (male) / 6–16 months (female); completion — behavioral/social maturity 12–24 months (memory still developing <24 months; wide-caliber literature to 36 months) → **W = 3–18 months (typical)**; lifespan ~12 years → **3–12%**. **Rhesus macaque (estimate-grade)**: puberty onset ~3.5 years, full sexual maturity 5 years (males; females 3–4); completion — the pubertal-to-adult laminar transition of working-memory activity completes ~5–7 years (including the 3× human-speed conversion) → **W = 0–3.5 years (typically 1–3)**; lifespan 25–30 years → **3–12%**. Evidence grades: mouse/human A (this paper's anchor chain); rat/dog B (behavioral direct measurements, consensus bands); rhesus C (estimate: published WM-development studies plus the 3× conversion, no single locked endpoint window) — graded as such, not forced into one scale. Reading: W measures the **brain plasticity window** — the functional-reorganization period after puberty but before the last function matures (mouse prefrontal adolescent rewiring; human late-adolescent executive-function completion). Extended across four species, W as a fraction of lifespan is: mouse 2–4%; rat 0.7–2%; dog 3–12%; human 2.5–7.5% (rhesus 3–12%, estimate-grade) — **a small, order-consistent slice of lifespan (≤ 10–12%) but not a precise constant** (wording downgraded from "roughly conserved"), and in every species the last-maturing function is prefrontal/executive-socio-cognitive, suggesting the tail is a prefrontal-dependent reorganization window rather than an arbitrary transition. **Grade: first-generation literature-anchored (Hart/Neuron/Nat Commun chain), not independently tested by this paper's data** — reported as a preregistered candidate observable for future dual-marker data (whose first age point at 2 months already covers the mouse completion point). This subsection is the paper's smallest constructive exit from audit to building.

---

## 6. Future-data specification and the five-sweep radar close-out

**Minimal specification (dual-marker design).** Same-batch animals carrying both marker families: physiological performance battery + frailty index (monthly longitudinal) + maturity markers + snRNA; 6 age points spanning 2–15 months × 4–6 mice (24–36 animals); ≥ 5,000 nuclei per tissue. Rationale: the dual markers pin the unidentifiable α, collapsing conditional intervals into true intervals. Optional developmental extension (+8–12 animals at PND 21/28) to cover the completion point itself. The multi-anchor upgrade (docs/spec_future_data.md §2a) keeps the animal count fixed and cross-calibrates vitality values against non-age anchors. func − λ·inflammation (§5.6) is the first-draft vitality endpoint.

**Why public data cannot close the gap (radar R1–R5 close-out).** Five rounds of full-web sweeps with frozen gates establish the negative space systematically rather than anecdotally. **R1**: Regeneron multi-tissue rodent series (earliest point 6 months — zero developmental coverage) and a whole-lifespan 4-tissue bulk series (n = 1 per point — no replicates, CI discipline unexecutable) — rejected. **R2**: ENCODE4 postnatal time course — the single partial hit, promoted to measurement (§5.5). **R3**: PanSci (GSE247719; 3–23 months) — registered as the executable joint-design candidate: brain points at 3/6/12/16/23 months with replicates; the executed synthesis instead drew its adult points from TMS FACS brain (the +81% scale-jump block, §5.5), and PanSci's own cross-source scale-compatibility check remains unexecuted (Appendix B); a PFC snRNA dataset with raw-only distribution (no processed matrix); a paired muscle-function/RNA-seq study — registered as the only phenotype+transcriptome pairing evidence, n too small. **R4**: the Hahn 15-brain-region bulk series (the attribution triangle, §5.5); GSE58827 liver development (the liver CI, §5.5); an astrocyte FACS course covering 4–6 months (panel not applicable — the "ages without panel" precedent, as with Ham et al.); the human-side verdict that no 18–25-year transcriptomic density existed. **R5**: the correction round — the PsychAD DLPFC lifespan atlas (Nature 2026) shows that the human-side verdict needed amendment (a 0–97-year atlas with adolescent and young-adult bins now exists; logged as a v2 candidate, does not close the v1 anchor); two postnatal-liver single-cell series (P1/3/7/21/56 and a hepatocyte-maturation study to P24–P60) logged as exploratory inter-check candidates for the liver anchor; rejections on tissue (kidney lifespan atlas), modality (10-organ proteomics with a 4-month point), and panel (astrocyte course). Net outcome: **no functionally measurable density at 4, 5 and 6 months was identified in public data under the sweeps** (the datasets that do cover those ages fail on panel applicability, modality, or tissue); cross-cohort synthesis of a brain plateau curve is blocked by the cross-modal scale discontinuity (§5.5) — PanSci itself contributes brain points at 3/6/12/16/23 months, so point density is binding only for an ENCODE4-based synthesis (fewer than 3 measured points in its 4–18-month domain), not for the joint design; and the synthesis upgrade condition surfaced by ENCODE4 (any future dataset must cover 2–15 months with ≥ 3 points) is *exactly* the specification's 6-point design — the audit independently validates the design it motivated. A human-side register note: the PsychAD DLPFC lifespan atlas (284 donors, 0–97 years, 1.3M nuclei) is logged as a v2 candidate (exploratory) and changes no criterion of this paper.

### 6.1 Closing statement: found ≠ measured

The paper's "found" and its "cannot" have exact meanings. **Found**: the first-generation localization of the maturity-completion point — the three-layer structure (completion point / conservative band / sexual-maturity landmark) and the post-pubertal tail observable, evidenced by literature anchoring cross-checked by two wing-level measured CIs (muscle [0.833, 2.0] months; liver [0.016, 0.411] months). **Cannot**: curve-level direct measurement of the completion point under the locked criteria — closed by the four gates plus the five-sweep finding that no 4–6-month functional-measurement density was identified under the frozen gates. The first is the paper's claim; the second is the argument fixing the first's precision — "cannot" is not "did not find", it is the honest account of why the conservative band has the width it has. Curve-level measurement is inherited by the specification experiment. Nothing in this paragraph overclaims in either direction; both halves are archived with their preregistrations.

---

## 7. Limitations

1. No independent discovery-side replication → evidence grade downgraded one level (declared in §2).
2. The liver deceleration is exploratory: the sole survivor of 17 multiple tests, and the locked validation sets contain no liver.
3. Bulk resolution: composition effects dominate (the project's second verification of this lesson); cell-type-level func is not executable on public data.
4. α is unidentifiable: the conditional mapping is not an interval estimate.
5. Novelty posture: Ferreira 2021 (Trendy on GSE132040) and Schaum 2020 occupy adjacent ground; the differentiation of this work is the preregistered criterion framework, the one-shot validation replay, the composition evidence pair, and the three-layer localization with the tail observable. The _func dimension is finalized under "inestimable" wording. **Reconciliation with Schaum 2020**: their gene-level LOESS clusters' nonlinear shifts and our axis-level near-linearity are not in contradiction — averaging across gene clusters yields near-linear axes; this paper is the axis-level formalization and preregistered check of their finding.
6. The human side is bin-coarse (10-year bins, no <20-year anchor); the inestimability of the human maturity point is a design conclusion, not a biological claim.
7. The wing-level CIs carry the modality caveats of their sources: the muscle CI is descriptive-grade (n = 2 animals/point; nuclei-level bootstrap only); the liver CI is exploratory (FPKM-only pipeline deviation). Neither substitutes for a brain-side interval.

---

## 8. Data and code availability

Frozen criterion and preregistration documents: commit chain 36fcdcf … tag v1.0-atlas-audit and successors (v1.2, v1.5). Analysis: Kaggle kernels (m2/m3/m4/m5/m6 series) plus the local M7 power simulation (notebooks/m7_power_sim/) and the shared utility kernel plato-plateau-assets (scoring and inference primitives, versioned). Dataset inventory and per-entry verdicts: MANIFEST.csv (final state, including all radar accept/reject decisions with reasons). Radar sweep search protocol (PRISMA-style, per-dataset verdicts): Appendix B and docs/radar_sweep_protocol.md. Number-to-artifact map: Appendix C. Power-simulation report: docs/m7_power_sim_report.md + results/m7_power_sim/. Close-out tables of all inestimable items: docs/spec_future_data.md §4. **Archive: Zenodo concept DOI 10.5281/zenodo.25146921** (GitHub-integrated archive of the inewme/plato repository; version DOI for the v1.5-maturity-localization snapshot: 10.5281/zenodo.25146922, tag at HEAD 1a9cf33). Subsequent tags mint new Zenodo versions; existing versions are never overwritten (timestamp discipline, docs/zenodo_osf_archive.md §3). Per-result artifact directories: results/m2_liver_bulk/, results/m6_radar/ (liver_dev/, brain_plateau_joint/, sweep verdicts R1–R5), results/m7_power_sim/, results/figures/fig1–fig3.

## Author contributions / funding / conflicts

Placeholder — user decision (per closing discipline, the agent does not submit).

---

## Appendix A — Red-team mock review (preregistered answers; full document: docs/review_simulation.md)

Ten attack lines were pre-run from the perspective of a maximally hostile reviewer (aging biology + computational methodology), each with a pre-drafted defense. Discipline: only claims the paper actually makes are attacked.

**R1 — "All main findings are downgraded or inestimable; what is the contribution?"** The paper's claim is an audit, not a discovery: four quantified gates, a 3/3 preregistered replay, and a discriminator landing exactly as registered. The negative result is delivered as a reproducible criterion chain with three constructive exits (first-generation anchors, the tail observable, the dual-marker specification). The evidence-grade downgrade is declared, not hidden.

**R2 — "The liver deceleration is the sole survivor of 17 tests; why report it?"** §3 downgrades it to exploratory with both reasons stated. It is retained because the frozen criteria mandate "pass → report + grade" — as-is reporting is more auditable than silent deletion — and because it echoes the only concordant human-side signal (GTEx male liver ρ = −0.152, p = 0.055), flagged "awaiting future data".

**R3 — "Is the endpoint set cherry-picked? Is 'last function to mature' circular?"** The endpoint set is preregistered; the leave-one-endpoint-out table exposes the dependence openly (T* redundant to interior endpoints, uniquely sensitive to the terminal one) — that exposure is the direct evidence for why preregistration is required. Circularity fails: every endpoint is an independent physiological measurement (CYP activity, albumin, optomotor vision, executive-function trajectories), none derived from this paper's data.

**R4 — "The CYP2C9 window's 12-year end is a judgment call; is the sensitivity conclusion robust?"** Registered as-is in the sensitivity table: that endpoint declines linearly without a sharp plateau, so adolescence onset was taken conservatively; moving it to 18 years only shifts the "remove executive function" row (T* 12 → 18) and does not change the qualitative conclusion (unique sensitivity to the terminal endpoint).

**R5 — "n = 1–3 animals per age point; insufficient power."** The frozen criteria include the CI-width rule (width > 0.6 × span or touching an edge → inestimable); several conclusions in this paper are precisely "inestimable" rather than forced point estimates. Insufficient power is not the object of criticism here — it is a quantified output that feeds the specification (≥ 4–6 animals/point): the M7 simulation now reports the minimum detectable effect under each design (§3 Gate 2, §5.2; results/m7_power_sim/).

**R6 — "Overlap with Schaum/Ferreira — where is the novelty?"** The reconciliation is in §7 item 5: gene-level LOESS nonlinear shifts are compatible with axis-level near-linearity; this paper is their axis-level formalization and preregistered check. Three components are new relative to both: the composition-effect evidence pair, the four-branch discriminator with α conditional mapping, and the future-data specification. Differentiation wording follows the novelty-verdict downgrade (methods + recheck + limited new biology).

**R7 — "Replay passes at tissue level 3/3 but is not executable at cell level — does validation succeed?"** P1 (direction + magnitude at tissue level) is the preregistered prediction's body and passed 3/3 as reported. The cell-level non-executability causes (animal-column inconsistency; biased barcode join) are closed out into the specification table — a data-quality audit output, not a concealment. Fixed vocabulary: p1_tissue_pass_celltype_not_executable.

**R8 — "Is func inestimable because your scoring method is bad?"** The root cause is quantified to data structure, not method: SNR 23× (pilot), the single-cell structural gap (aged hepatocyte capture collapse), and no second data source. The pipeline itself passed the M2→M3 consistency registration (42/44 genes; identical rank_score implementation), and an exact recomputation (bulk_func_recomputed; per-sample diff = 0) proves the scoring is reproducible to the sample. Method problems and data-structure problems have been separated; the latter is the source of inestimability.

**R9 — "W is literature arithmetic; why call it a testable observable?"** Both ends of W are published independent measurements (Neuron 2024 / Nat Commun 2023 / eLife 64567 / Front Vet Sci 2021 / J Neurophysiol 2023), with a 4-species pattern carrying evidence grades (A/B/C). "Testable" is concrete: the future dual-marker experiment's first age point (2 months) lands directly on the mouse completion point, so W can be falsified experimentally. Wording follows the downgrade discipline: "preregistered candidate observable, not independently tested by this paper's data".

**R10 — "Why not just run the specification experiment yourselves?"** This paper's scope is the public-data audit plus the specification output; the wet-lab experiment (24–36 dual-marker animals) is outside a computational paper's scope, and the specification (with size estimates) is written for collaborator handover.

**Un-attacked points (self-check).** (i) The α-mapping reductio demonstration values could be stripped of their warning column in secondary citation — the warning is embedded in the paper and repeated in figure legends. (ii) The erratum (bulk func no net change) versus the original M3 report text — dual-registered (erratum appendix + §3.1), pointing to the recomputation evidence (kernel log + per-sample CSV diff = 0).

---

## Appendix B — Radar sweep search protocol (PRISMA-style; full document: docs/radar_sweep_protocol.md)

Five full-web sweeps (R1–R5, 2026-12-12 → 2026-12-13) were run under frozen inclusion gates, unchanged across rounds: (1) serves the 2–6-month functional-measurement density goal or the human 18–25-year anchor; (2) panel applicable (hepatic-type func / synaptic sets scorable); (3) RNA modality; (4) ≥ 3 biological replicates per point (n = 2 only via the registered descriptive-grade clause); (5) quality passes M6 thresholds. Sources: GEO/SRA/ENA, ENCODE portal, PubMed/PMC, AD Knowledge Portal, atlas indexes. Reopen condition (frozen): a PND-level dataset (≤ P7 spacing) covering 0–3 months and ≥ 24 months, ≥ 2 tissues, ≥ 3 animals/point.

| Round | Angle | Candidates | Verdicts |
|---|---|---|---|
| R1 | multi-tissue aging atlases | Regeneron mouse+rat (earliest 6 mo); GSE167665 whole-lifespan bulk (n = 1/point) | reject / reject (no developmental coverage; no replicates → CI discipline unexecutable) |
| R2 | postnatal time courses (directed) | ENCODE4 postnatal snRNA (PND4→18 mo, n = 2 animals/point) | partial hit → promoted to measurement (descriptive clause; muscle CI) |
| R3 | pan-aging single cell | PanSci GSE247719 (brain 3/6/12/16/23 mo, replicates, WT subset); GSE298260 PFC (raw-only); GSE152133 paired phenotype+RNA | registered as executable joint candidate (not loaded in the executed synthesis run); reject as cross-check source; reject for goals, kept as pairing-feasibility citation |
| R4 | brain/liver time courses; human 18–25 | GSE212336 Hahn (15 regions × 7 ages); GSE58827 liver dev (12 ages, FPKM); Ham et al. microglia/astrocyte FACS 2/4/6/9 mo; human-side scan | hit → attribution triangle; hit → liver CI; reject (panel not applicable — the "ages without panel" precedent); "no density" verdict, **amended at R5** |
| R5 | correction round: whole-lifespan scRNA, proteomics, human maps | PsychAD DLPFC 0–97 y (284 donors, 1.3M nuclei); Liang 2022 / Yang 2023 postnatal liver scRNA; kidney lifespan multi-omic; PXD047296 proteomics (4-mo point); astrocyte FACS; HuTAge | human-side major find → v2 candidate (v1 anchor unchanged); exploratory liver inter-check candidates; reject (tissue) / reject (modality) / reject (panel) / no new raw data |

**Two specific clarifications.** (1) *PanSci and the density claim*: PanSci's brain carries measured points at 3/6/12/16/23 months, so point density does **not** block a PanSci-based synthesis; the density statement (fewer than 3 measured points in the 4–18-month domain) binds only the ENCODE4-based synthesis (0.13–2 months + 18 months, with the 2→18-month gap). The binding prerequisite for any cross-source synthesis is the scale-compatibility check — the executed ENCODE4+TMS-FACS join falsified direct concatenation (+81% jump, ΔBIC = 2.28), and PanSci's equivalent check has not been executed (registered, not run). (2) *PsychAD*: the v1 anchor is unchanged for access-and-density reasons, not panel or modality — the data require registered DUA-gated access (AD Knowledge Portal) and the per-donor age distribution inside the 12–19/20–39 bins is unverified (the 18–25-year span may be sparse); panel (synaptic) and modality (snRNA) are both applicable.

---

## Appendix C — Number-to-artifact map (audit trail)

Every load-bearing number in the paper, with its archived artifact. All paths relative to the repository root; CSV row/column identified where a single number is at stake. Definitions of derived quantities are stated at first use.

| # | Number (section) | Artifact (path · row) | Definition / note |
|---|---|---|---|
| 1 | δ_noise = 114.7, δ_bio = 4.95, 23× (§3 Gate 1) | results/m2_func_scrna_pilot/liver_scrna_loo_vs_deltabio.csv · row 2 (droplet, func) | δ_noise = max over age points of the leave-one-out SD of the age-level pseudobulk mean (only the 3-mo point has n = 3); δ_bio = 10% × \|first→last age span\| (1→21 mo, span 49.5). Rank-centered func-score units. Bulk-side counterpart (results/m2_liver_bulk/loo_noise_vs_delta_bio.csv · row M/func): δ_noise 716.1 vs δ_bio 123.5 — the same gate fails on both structures |
| 2 | liver single breakpoint: ΔBIC 8.6, t-CI [4.5, 16.5] mo, HPD [4.5, 13.5], slope ratio 0.396 (§3) | results/m3_atlas_batch/atlas_structure_verdicts.csv · row (liver, M, main) | ΔBIC = BIC(linear) − BIC(1-brk); slope ratio = s2/s1 (deceleration) |
| 3 | dual breakpoints 0/17; 16 organs near-linear (§3) | same file · all M rows (verdict_dual column) | ΔBIC_2brk < 6 in 17/17 |
| 4 | GTEx 13/13 near-linear (§5.2) | results/m4_gtex/m4_gtex_verdicts.csv (delta_bic_1brk column) | per-sample fit, bins with n ≥ 3 |
| 5 | Calico replay PASS 3/3 (kidney −116→262; lung 344→466; spleen −157→223) (§4) | results/m5_calico/calico_locked_predictions.csv | old-vs-young axis movement, RAW.tar canonical processing |
| 6 | muscle plateau onset CI [0.833, 2.0] mo; ΔBIC −12.9; bootstrap 100% (§5.5) | results/m6_radar/encode4_maturity/plateau_onset_point.csv (row Gastrocnemius) + plateau_onset_ci.csv (dbic_le_minus6_frac = 1.0) | ENCODE4 kernel sign convention (ΔBIC = BIC(structured) − BIC(linear), pass ≤ −6); nucleus-level bootstrap B = 500 |
| 7 | cortex early-window slope +157, CI [80, 121]/mo (§5.5) | plateau_onset_point.csv (slope_PND4_PND25 = 157.4) + plateau_onset_ci.csv (slope_ci 80.2–120.8) | point estimate: bundle-level unweighted means; CI: nucleus-pooled resampling (aggregation mismatch recorded, §5.5) |
| 8 | liver dev CI [0.016, 0.411] mo (§5.5) | results/m6_radar/liver_dev/liver_dev_plateau_ci.csv | FPKM-based, exploratory |
| 9 | joint curve ΔBIC = 2.28; +81% jump (469→851); Hahn bulk @3 mo = 7106 (§5.5) | results/m6_radar/brain_plateau_joint/joint_curve.csv + plateau_ci.csv; results/m6_radar/hahn_tri/triangulation.csv | 9-point executed synthesis (ENCODE4 cortex + TMS FACS brain) |
| 10 | health re-coding: 14/17 decline, 6 significant, inflammation share median 62%, WBC rising (§5.6) | results/m3_health_score/health_verdicts.csv | health = func − λ·inflammation, λ = 1 |
| 11 | MDE (power simulation): mouse knee 4σ / bump 3σ; GTEx knee 1.5–3σ / bump 1–1.5σ (§3 Gate 2, §5.2) | results/m7_power_sim/mde_mouse_17organs.csv + mde_gtex_13tissues.csv | residual bootstrap, B = 300/amplitude, seed 20261213; method in docs/m7_power_sim_report.md |
| 12 | α-mapping reductio values (brain −717 mo, spleen −222 mo) (§5.3) | results/m3_atlas_batch/discriminator_outcome.csv + discriminator_inputs.csv | demonstration-only, forbidden as estimates |

---

## References

1. Tabula Muris Consortium. A single-cell transcriptomic atlas characterizes ageing tissues in the mouse. *Nature* 583, 590–595 (2020). doi:10.1038/s41586-020-2496-1
2. Schaum, N. et al. Ageing-induced changes in gene expression — single-cell and bulk transcriptomics of 17 mouse organs across the lifespan. *Nature* 583, 599–602 (2020). doi:10.1038/s41586-020-2499-y
3. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020). doi:10.1126/science.aaz1776
4. Hart, S. N., Cui, Y., Klaassen, C. D. & Zhong, X.-B. Three patterns of cytochrome P450 gene expression during liver maturation in mice. *Drug Metabolism and Disposition* 37, 116–121 (2009).
5. Reference values for serum proteins of common laboratory rodent strains. *J Am Assoc Lab Anim Sci* (2009). PMC2715929.
6. Lacroix, D. et al. Ontogeny of human hepatic microsomal CYP3A4 (1997), as cited in de Wildt, S. N. Cytochrome P450 3A: ontogeny and drug disposition.
7. Cytochrome P450 and FMO families: age-dependent differences in expression and functional activity. *Pediatric Research* (2017). doi:10.1038/pr.2017.226
8. Protein binding predictions in infants. PubMed 12049488.
9. Principles of hemostasis in children: models and maturation (McGill review; Andrew et al. normative data).
10. Prusky, G. T. et al. Rapid quantification of adult and developing mouse spatial vision using a virtual optomotor system. *Invest Ophthalmol Vis Sci* 45, 4611–4616 (2004).
11. Sale, A. et al. Acceleration of visual system development by environmental enrichment.
12. Comparing postnatal development of gonadal hormones and associated social behaviors in rats, mice, and humans. *Endocrinology* 159, 2596 (2018).
13. Does puberty mark a transition in sensitive periods for plasticity in the associative neocortex? PubMed 27590721.
14. Normal pubertal development: clinical aspects (clinical review; Tanner staging).
15. Reorganization of adolescent prefrontal cortex circuitry is required for mouse cognitive maturation. *Neuron* 112(3), 421–440.e7 (2024). doi:10.1016/j.neuron.2023.10.024
16. A canonical trajectory of executive function maturation from adolescence to adulthood. *Nature Communications* (2023). doi:10.1038/s41467-023-42540-8
17. Kimmel, J. C. et al. Murine single-cell aging atlas (Calico). *Cell Reports* (2019). PMID 31754020.
18. Tabula Sapiens Consortium v2. *Cell* / figshare 27921984.
19. Hahn, M. A. et al. *Cell* (2023). PMID 37591239 (15 brain regions × 7 ages, bulk; GSE212336).
20. PanSci: panoramic cell population dynamics in mammalian aging. PMC11910726 (GSE247719).
21. ENCODE4 mouse postnatal development time course. (2024). PMC11195270.
22. Ontogeny of hepatic energy metabolism (postnatal liver, GD17.5–D60, FPKM). *PLOS ONE* (2014); companion lncRNA study *PLOS ONE* (2015). GSE58827.
23. Nikopoulou, C. et al. Hepatocyte maturation and zonation. *Nature Aging* (2023). doi:10.1038/s43587-023-00513-y (E-MTAB-12579).
24. Ferreira, R. et al. Trendy: segmented regression analysis of expression dynamics (2021) — prior application to GSE132040.
25. Liang, Y. et al. Temporal analyses of postnatal liver development and maturation by single-cell transcriptomics. *Developmental Cell* 57, 398–414.e5 (2022). PMID 35134346.
26. Yang, L. et al. Determination of key events in mouse hepatocyte maturation at the single-cell level. *Developmental Cell* 58, 1996–2010.e6 (2023). PMID 37557173.
27. Yang, H. et al. Lifespan single-cell transcriptomic atlas of the human prefrontal cortex. *Nature* (2026). doi:10.1038/s41586-026-10271-7; companion resource: Fullard, J. F. et al. *Scientific Data* (2025). doi:10.1038/s41597-025-04687-5.
28. Shavlakadze, T. et al. Multitissue, multi-time-point transcriptomic atlas of aging in mice and rats. *Science Advances* (2026). doi:10.1126/sciadv.ady8401.
29. Rat developmental staging and sexual-maturity milestones. *eLife* 64567; working-memory adult level ~P50 (male adolescent rat); mPFC dendritic pruning P35→P90: Koss et al. 2014 (PMC5053848).
30. Dog puberty and behavioral/social maturity. *Frontiers in Veterinary Science* (2021). 643085; Merck Veterinary Manual (social maturity, wide caliber).
31. Rhesus macaque puberty and working-memory laminar transition. *J Neurophysiol* (2023). doi:10.1152/jn.00294.2023; NC3Rs macaque life history.

*Reference list note*: entries 19–28 and 30–31 are cited from the project's verified MANIFEST/archive records (verification dates in MANIFEST.csv); bibliographic details were re-checked against primary pages during the M6 sweeps where marked "verified_web". Any entry flagged unverified in the MANIFEST is cited here at the same evidence grade as in the project archive.

---

---

## Figures

![Graphical abstract: four panels — (1) three-layer structure of the first-generation localization (completion point, conservative band, puberty landmark) with the 4-species tail pattern; (2) two wing-level measured CIs — liver [0.016, 0.411] months, muscle [0.833, 2.0] months — and cortex still rising at 2 months, converging on ≈ 2 months; (3) the preregistered audit — four gates plus the five-sweep radar close-out and the cross-cohort scale jump; (4) the minimal dual-marker specification that would convert conditional intervals into true intervals.](graphical_abstract.png){width=6.5in}

**Figure 1.** Male bulk aging-axis trajectories across 17 mouse organs (GSE132040, ages 1–27 months). Dual breakpoints are supported in 0/17 organs; a single breakpoint passes ΔBIC ≥ 6 only in liver (deceleration, slope ratio 0.396) — downgraded to exploratory. This structure audit is the precision-boundary argument for the first-generation localization. (results/figures/fig1)

![Figure 1](fig1_m3_17organ_trajectories.png){width=6.5in}

**Figure 2.** Composition evidence pair: pooled hepatocyte functional scores are flat across 1–21 months while Kupffer and NK compartments fall sharply; bulk func shows no net change (oscillating around ~12,000) — cell-type-level decline is masked by the dominant flat hepatocyte signal and composition drift at the bulk level. (results/figures/fig2)

![Figure 2](fig2_liver_composition_pair.png){width=6.5in}

**Figure 3.** Human adult aging axes (GTEx v8, 13 tissues, 24.5–74.5 years): near-linear in 13/13 tissues (ΔBIC_1brk < 6). No anchor below 20 years exists by design, so the human maturity-completion point is inestimable on public data. (results/figures/fig3)

![Figure 3](fig3_m4_gtex_13tissue_trajectories.png){width=6.5in}
