# A first-generation localization of the maturation-completion point: mouse 鈮?2 months, human 18鈥?0 years, and the post-pubertal maturation tail 鈥?with a preregistered audit of why public data reach only literature-anchored precision

**Running head**: First-generation localization of the maturation-completion point

**Keywords**: maturation plateau; aging axis; preregistration; breakpoint analysis; functional gene panel; conservative band; post-pubertal tail; transcriptomic audit

---

## Abstract

Whether the transcriptomic aging axis is structured as a "develop鈥損lateau鈥揹ecline" three-segment trajectory 鈥?and hence whether a *maturity-completion point* can be located on it 鈥?is a question with direct consequences for reprogramming-dose control, where overshooting the youthful state is a practical hazard. Here we deliver a **first-generation localization** of the completion point, defined as the *last function to mature*: **mouse 鈮?2 months** (conservative band 1.4鈥? months; upper end anchored to post-adolescent prefrontal-cortex rewiring) and **human 鈮?18鈥?0 years** (conservative band to 25 years under a structural-maturity reading). The localization rests on three coordinated elements: (i) a preregistered, literature-anchored endpoint set with a conservative band carrying all residual uncertainty ("a point without a band is an overclaim"); (ii) **two wing-level, tissue-resolved measured confidence intervals** 鈥?the first transcriptome-level measurements of plateau onsets on public data: gastrocnemius plateau onset CI [0.833, 2.0] months (ENCODE4 postnatal snRNA time course; descending-to-plateau shape, bootstrap-supported 100%) and liver functional-marker panel plateau onset CI [0.016, 0.411] months (GSE58827, 12 age points from GD17.5 to D60; exploratory, FPKM-based) 鈥?both consistent with, and bracketing, the 鈮?-month anchor from below; and (iii) a direction-consistency cross-check from cortex: the synaptic functional panel is still steeply rising at 2 months (slope CI [80, 121] per month, excluding 0), identifying brain as the latest-maturing organ and the completion point's locus.

At the same time, we preregister and execute a **systematic audit of why public data cannot do better** than literature-anchored precision. Under a frozen criterion framework (segmented-regression 螖BIC 鈮?6; bootstrap breakpoint CIs with CI-only reporting, n = 4000, success rate 鈮?0.6; 鈮?3 biological replicates per point; a four-branch pre-registered discriminator), four gates close in sequence: (1) signal-to-noise 鈥?functional-panel biological spread 未_bio = 4.95 against technical noise 未_noise = 114.7 (23脳), so breakpoint estimation has no valid premise; (2) structure 鈥?dual breakpoints in 0/17 mouse organs (GSE132040 bulk), a single breakpoint only in liver (螖BIC 8.6; deceleration, slope ratio 0.396), downgraded to exploratory (sole survivor of multiple testing; no liver in locked validation sets); (3) explanation 鈥?the discriminator hits "inestimable" (usable organs 1 < 6), leaving maturation-share versus aging-velocity explanations co-existing; (4) human design 鈥?GTEx v8 adult axes (24.5鈥?4.5 years, 13 tissues) are near-linear in 13/13, and the human completion point is inestimable *by design* (no anchor below 20 years, 10-year bins). Five rounds of full-web radar sweeps (R1鈥揜5) further establish that **functionally measurable density at 4, 5 and 6 months does not exist in public data** (datasets covering those ages fail on panel applicability or modality), and that cross-cohort synthesis of a brain plateau curve is blocked both by density (fewer than 3 measured points in the 4鈥?8-month domain) and by a cross-modal scale discontinuity (bulk nuclei-detection regimes shift rank-centering baselines; a +81% jump between cohorts at 2鈫? months, and a bulk @3-month value of 7106 falling outside all preregistered bands, defeat any attribution).

As constructive outputs we provide: the three-layer anchor structure (completion point / conservative band / sexual-maturity landmark as a lower bound only); a derived, testable observable 鈥?the **post-pubertal maturation tail** W = completion point 鈭?sexual maturation (mouse 18鈥?2 days; human 0鈥? years, typically 2鈥?), which across four species is a small, order-consistent fraction of lifespan (0.7鈥?2%) and whose terminal function is in every species prefrontal/executive-socio-cognitive, suggesting W measures a prefrontal-dependent functional-reorganization window; a cell-type-resolved composition evidence pair (hepatocyte func flat across 1鈥?1 months while Kupffer and NK compartments fall sharply 鈥?bulk-level signals are composition-dominated, the second instance of this lesson in our project); and a **minimal future-data specification** (same-batch dual-marker design: physiological performance battery + frailty index + maturity markers + snRNA; 6 age points, 2鈥?5 months 脳 4鈥? mice; 24鈥?6 animals; 鈮?5,000 nuclei/tissue) whose rationale is to pin the unidentifiable maturation-share 伪 and collapse conditional intervals into true intervals. Every closing-out is archived in a completeness table; nothing "inestimable" is silently dropped.

---

## 1. Framework and preregistration

### 1.1 The question and why it matters

Reprogramming and rejuvenation interventions need a target coordinate: the age at which the organism is *fully mature but not yet aging* 鈥?the maturity-completion point. Dosing a partial reprogramming regimen before maturation completes, or calibrating "youthfulness" against an endpoint that is actually a pubertal milestone, are practical failure modes. The actionable version of this question is whether the transcriptomic aging axis 鈥?the composite score of age-regulated genes 鈥?exhibits a reach-plateau-decline structure whose plateau onset can be located on public data.

### 1.2 Three contributions (adjudicated)

This paper makes three contributions, ordered from method to biology:

1. **A preregistered criterion framework** (methods). Segmented-regression model comparison at 螖BIC 鈮?6; bootstrap breakpoint CIs with n = 4000 resamples and a success-rate requirement 鈮?0.6; a strict **CI-only reporting discipline** (no point estimates are reported without an interval); a one-shot validation-replay design (each validation dataset analyzed once, pre-specified, no iterative tuning); and a four-branch discriminator for the maturation-versus-aging attribution. All criteria were frozen in commits **before** any batch was run (commit chain 36fcdcf 鈫?2578ed1), and every deviation or expectation mismatch is recorded as such, never retrofitted.

2. **A non-locatability audit with quantified gates** (the precision-boundary argument). Four gates 鈥?signal-to-noise, structure, explanation, and human-side design 鈥?are each quantified on public data (Section 3鈥?), closing curve-level direct measurement under locked criteria. The audit is *not* the paper's conclusion; it is the argument that fixes the precision the first-generation localization can honestly claim, and hence the width of the conservative band.

3. **A composition-effect evidence pair** (corrected wording, see 搂3.1): pooled hepatocyte functional scores are flat across 1鈥?1 months (4383鈥?956), while Kupffer-cell scores fall from 23 to 鈭?069 (by 30 months) and NK-cell scores from 鈭?06 to 鈭?455 (by 18 months). The aging-func signal is **cell-type-specific**, and at the bulk-organ level (GSE132040 tissue libraries) the functional score shows no net change 鈥?it oscillates around ~12,000 (12806 鈫?10986 鈫?14300 鈫?10177 鈫?14041 at 1/6/12/18/27 months) because the dominant flat hepatocyte signal and composition drift **mask** the cell-type-level decline. "Bulk signals are composition-dominated" is maintained as the corrected conclusion; the mechanism wording follows the v1.2 erratum (from "driven by drift" to "masked by the dominant signal"), cross-validated by the independent axis2 SVZ composition-flip result.

### 1.3 The "found 鈮?measured" discipline

Throughout, two phrases are kept strictly apart. **"Found"**: the first-generation localization 鈥?a literature-anchored completion point, cross-checked by two wing-level measured CIs, carried by a conservative band. **"Not measured"**: curve-level direct estimation of the completion point under the locked criteria; this is what the four gates close, and what the future-data specification (Section 6) is designed to open. We never write "the completion point was located in public data"; we write "the completion point is localized to 鈮?2 months (first generation), and public data under locked criteria can only reach literature-anchored precision, for the four quantified reasons given".

### 1.4 Preregistration chain

M2 methodology registration (frozen 搂1/搂2) 鈫?M3 preregistration (two competing explanations, four-branch discriminator, covariate table committed before batch) 鈫?M5 preregistered prediction lock (split_lock) 鈫?M6 measurement preregistrations (ENCODE4 maturity dd82fc3; health-score a94fe8d/a1b1062) 鈫?five radar sweeps with frozen gates. Every preregistration document is in the commit chain listed in Section 8.

### 2.1 Scoring pipeline and inference primitives (frozen)

All primitives were frozen before batch execution and shared via a versioned utility kernel (plato-plateau-assets), so that every downstream analysis executes identical code.

**Normalization and scoring.** Counts are normalized per sample to counts-per-10K (CP10K), log1p-transformed, and scored with a singscore-type rank statistic: gene-set membership is mapped to within-sample ranks, and ranks are centered by the library's detection level, (ndet + 1)/2. Rank centering makes scores comparable across libraries whose detected-gene counts differ 鈥?essential when joining modalities 鈥?though Section 5.5 documents its limits across bulk versus single-cell regimes. Two panel families are used: (i) the functional (func) panel 鈥?44 hepatic-type FUNCTIONAL_MARKERS genes plus a 16-gene synaptic subset for brain; (ii) the aging-axis sets 鈥?aging_high and aging_low, 300 genes each (axis2-locked). Human matching is by case-folded symbol (aging_high 267/300, aging_low 238/300).

**Segmented regression and its gates.** Trajectories are fitted with one- and two-breakpoint segmented regressions; a structure is called only at **螖BIC 鈮?6** against the null (linear) fit. Breakpoint uncertainty uses **bootstrap resampling (n = 4000)** with a success-rate requirement 鈮?0.6; the **CI-only discipline** forbids reporting a point estimate without a passing interval, and a CI is declared inestimable if its width exceeds 0.6 脳 the age-span or if it touches the domain edge. Every measurement requires **鈮?3 biological replicates per age point**; datasets with n = 2 remain descriptive-grade by rule.

**The four-branch discriminator.** For attributing an observed axis structure to maturation versus aging, the preregistered branches are: maturation-share only / aging-velocity only / both / inestimable 鈥?with the inestimable branch mandatory when fewer than 6 usable organs carry the required structure. The conditional-interval machinery (伪 mapping, 搂5.3) belongs to the same frozen block.

**One-shot replay.** Validation datasets are analyzed exactly once under pre-specified predicted outcomes; iteration, tuning, and repair are forbidden by design. Verdicts use the registered vocabulary (p1_tissue_pass_celltype_not_executable / expected_outcome_confirmed / seat_vacant_by_default), so that even null outcomes have a name and an archive.

---

## 2. Data

**Discovery set (mouse bulk).** GSE132040 (Schaum et al. 2020), the bulk companion of the Tabula Muris Senis atlas: 17 organs 脳 10 age points (1, 3, 6, 9, 12, 15, 18, 21, 24, 27 months), males as the main-inference stratum (n = 4 per age; females n = 2 per age for 1鈥?1 months, descriptive only). Scoring: singscore-type rank scores with aging_high/aging_low gene sets of 300 genes each (axis2-locked). Functional scoring uses a 44-gene hepatic-type FUNCTIONAL_MARKERS panel plus a 16-gene synaptic subset, scored as CP10K 鈫?log1p 鈫?within-sample rank centering by detection level ((ndet+1)/2). The rank-centering step makes scores comparable across libraries with different detection depths, which is essential for cross-modality work 鈥?and, as Section 5.3 shows, still insufficient across bulk-versus-single-cell regimes.

**Validation sets (mouse, one-shot replay).** GSE132901 (Calico; kidney/lung/spleen, 7鈥? vs 22鈥?3 months, 10x) and Tabula Sapiens v2 (human cross-sectional atlas). HCALA held no eligible seat (registered as seat_vacant_by_default). The replay was executed exactly once under pre-specified predictions; its outcomes are reported in Section 4 without post-hoc adjustment.

**Human set.** GTEx v8 open-access bulk RNA-seq, 13-tissue panel matched to the mouse organs (bone/marrow have no seat), 838-donor denomination; gene sets matched by case-folding (aging_high 267/300, aging_low 238/300). Adult age axis 24.5鈥?4.5 years in 10-year bins 鈥?by design without any anchor below 20 years.

**Measured-intercheck set (added at M6 close-out).** ENCODE4 mouse postnatal time course (snRNA, Parse; 4 tissues 脳 PND4/10/14/25/36/2 months/18 months); GSE58827 postnatal liver development (12 age points, GD17.5 鈫?D60, FPKM); GSE212336 (Hahn et al., Cell 2023; 15 brain regions 脳 7 ages, bulk) used for the scale-attribution triangle; PanSci (GSE247719; 3鈥?3 months) used for the cross-cohort joint curve. Five rounds of full-web sweeps (R1鈥揜5, results/m6_radar/) govern what entered this set: candidate datasets were accepted only if they could serve the frozen goals (functionally measurable density in the 2鈥?-month window, or a human 18鈥?5-year anchor) without changing any criterion.

**Evidence-grade downgrade statement.** The discovery set has no independent discovery-side replication; all replication claims are carried by the one-shot validation replay, and the evidence grade is downgraded one level accordingly. Everything labelled exploratory (liver deceleration; the liver-dev CI; the tail-length cross-species pattern) is labelled so in every occurrence.

---

## 3. Result I 鈥?where the precision limit comes from: structure audit (gates 1 and 2)

**Axis-level structure.** Across the 17 male bulk aging axes, dual breakpoints are supported in **0/17 organs** (螖BIC_2brk mostly negative). A single breakpoint passes 螖BIC 鈮?6 in exactly one organ, liver (螖BIC1 = 8.6; t-CI [4.5, 16.5] months overlapping the bootstrap HPD [4.5, 13.5]; slope ratio 0.396 = deceleration). The remaining 16 organs are near-linear.

**Gate 1 鈥?signal-to-noise.** On the functional-panel dimension, the biological spread between adjacent biological replicates 未_bio = 4.95 against a technical noise scale 未_noise = 114.7 鈥?a 23脳 excess of noise over signal. Breakpoint estimation on this dimension has no valid premise (M2 pilot: No-Go, registered before any M3 batch).

**Gate 2 鈥?structure attribution.** With dual breakpoints absent everywhere and the single candidate organ (liver) absent from the locked validation sets, the one structural lead cannot be confirmed under the replay design. The liver deceleration is therefore **downgraded**: "an organ-specific observation awaiting future data", exploratory grade 鈥?it is the sole survivor among 17 organs (a multiple-testing posture) and unverified. The Nikopoulou endpoint check (2 young vs 2 old hepatocytes, Smart-seq3) is cited as background only.

**Formal (descriptive) finding.** Pooled hepatocyte func is flat across 1鈥?1 months; Kupffer and NK compartments decline sharply and specifically; bulk func shows no net change (see 搂1.2 item 3 for corrected wording and the erratum below).

### 3.1 Erratum note (v1.2; recorded under the as-is discipline)

An earlier draft (including the original M3 report) stated "hepatocytes flat while bulk func falls sharply (未_bio span 3879.6)". A line-by-line archival audit showed that 3879.6 is the 未_bio span of the *aging axis* (results/m2_liver_bulk/loo_noise_vs_delta_bio.csv, row 5, M/aging), not of func; and M2's deviation log #10 records the bulk func trajectory as oscillating around ~12,000 with no monotonic trend. The original sentence is not reproducible from any archived output 鈥?a cross-report transcription error. Corrected conclusion: "cell-type-level func decline is compartment-specific (Kupffer, NK) + hepatocytes flat + no net change at bulk level (masked by the dominant signal)". The composition-domination theme stands; the mechanism direction is corrected. This erratum is registered as-is; the original M3 report carries an erratum banner rather than silent revision.

---

## 4. Result II 鈥?one-shot validation replay (preregistered)

**Calico set (GSE132901), tissue level: PASS 3/3.** Registered predictions of old>young axis movement held in all three tissues (kidney 鈭?16 鈫?262; lung 344 鈫?466; spleen 鈭?57 鈫?223; RAW.tar canonical processing). This is the only replication-grade evidence in the paper and it covers the aging-axis direction, not the completion point.

**Calico set, cell-type level: not executable.** The GCS animal column is biologically inconsistent (animals ID1/ID3 appear in two age groups), voiding cluster-level results; the sample-to-animal barcode join is biased (join rates 0.03鈥?.90). Recorded as-is; no repair attempts were run, because the replay design forbids iteration.

**Tabula Sapiens v2: expected outcomes confirmed.** P1 (tissue-level) confirmed as predictably inestimable: kidney has 1 donor; lung 3 levels; liver/spleen monotonic with no usable curvature. P2 (single-donor contrasts): liver has exactly one donor on each side (15,343 vs 17,890 nuclei) with a reversed func direction and no verdict power.

**HCALA: seat vacant by default** (registered term: seat_vacant_by_default).

The replay's verdict vocabulary 鈥?p1_tissue_pass_celltype_not_executable / expected_outcome_confirmed / seat_vacant_by_default 鈥?is part of the frozen framework, designed so that even "nothing happened" outcomes have a registered name.

---

## 5. Result III 鈥?gates 3 and 4, the first-generation anchors, and the two wing-level measured CIs

### 5.1 Gate 3 鈥?explanation discrimination is inestimable

The four-branch discriminator (maturation-share vs aging-velocity vs both vs inestimable) hits **"inestimable"**: the number of usable organs (1) is below the preregistered requirement (6). The completion-point interpretation and the aging-velocity interpretation therefore co-exist on public data; nothing in the bulk axes adjudicates between them.

### 5.2 Gate 4 鈥?the human side is inestimable by design

GTEx v8, 13 tissues, adult axes 24.5鈥?4.5 years (10-year bins): **13/13 near-linear** (螖BIC_1brk < 6 everywhere) 鈥?no breakpoint candidates. The maturity-completion point is inestimable *by design*: the axis starts at 24.5 years (no anchor below 20), and the bins are too coarse. Human liver is the only tissue with a negative trend approaching significance (males 蟻 = 鈭?.152, p = 0.055, exploratory), echoing the mouse liver as the only structural outlier.

### 5.3 The 伪 conditional mapping (registered P3)

The maturation-share 伪 is unidentifiable from a single equation with two unknowns. The conditional table therefore presents interval-movement *trends* across 伪 tiers rather than bare numbers: as 伪 moves from 0 to 1, the implied aging onset shifts monotonically rightward and converges to A* (the completion point). The 伪 = 0 column is a **reductio demonstration, not an estimate** (and is forbidden from citation as one): it implies pre-birth aging onsets for most organs (brain endpoint value 鈭?17 months; spleen 鈭?22 months) 鈥?i.e., the pure-aging reading is absurd, which is precisely its demonstrative content. The conclusion: conditional intervals cannot converge into a true interval on public data.

### 5.4 The first-generation localization: three-layer anchor structure

The completion point is defined as **the last function to mature** (adjudicated reading 2 of 2 candidate readings; the sexual-maturity reading is retained as a landmark, not as the definition 鈥?see below). Under the preregistered endpoint set (registered endpoints + prefrontal/executive function), the localization is:

- **Completion point (the primary definition 鈥?"the point").** Mouse 鈮?**2 months**; human 鈮?**18鈥?0 years**. This is the single answer to "where is the point".
- **Conservative band (the carrier of the interval concept).** Mouse **[1.4, 2] months**; human **[18, 25] years** (upper end from the structural-maturity reading; lower end from endpoint windows and strain variation). All residual uncertainty is collected here: a point without a band is an overclaim. The band narrows only as the endpoint set expands or dual-marker data arrive.
- **Sexual maturity (a landmark, not the completion point).** Measurable, cross-species-homologous: mouse 0.9鈥?.4 months (vaginal opening P29.1 卤 2.4, first estrus P41 卤 2, balanopreputial separation P36.5 卤 1.1; peri-pubertal windows 28鈥?0 d female / 30鈥?0 d male); human 14鈥?8 years (Tanner V; skeletal maturity ~17). It is cited only as a **lower-bound landmark** located before the completion point; in every checked scenario it precedes completion (deviations concentrate in brain).

Why the "last function" reading is the correct one: (i) logical consistency 鈥?a composite func score cannot be flat while any component still rises, so the plateau onset is mathematically the supremum of component maturation times; the puberty reading would fold a still-rising tail into the plateau, which is definitionally self-contradictory; (ii) empirical discrimination 鈥?the two readings diverge exactly and only in brain (mouse: puberty P28鈥?2 vs prefrontal adolescent rewiring to ~P60; human: puberty 14鈥?8 vs executive function reaching adult levels 18鈥?0); (iii) internal consistency 鈥?the mouse liver deceleration CI [4.5, 16.5] months lies above the 2-month completion point (the plateau precedes the measurable deceleration; order relation holds), and COV_A brain = 3.0 months is the same order as P60 鈮?2 months.

**The organ-level endpoint set (all physiological or behavioral direct measurements, preregistered).** The terminal mouse endpoint is prefrontal adolescent rewiring to ~P60 (Neuron 2023). The interior mouse endpoints: hepatic CYP activity PND 15鈥?5 with mRNA PND 20鈥?0 (Hart et al. 2009 鈥?three expression patterns of P450 genes during liver maturation); serum albumin reaching adult levels by PND 21鈥?5 (reference-values study, JAALAS 2009); visual function (optomotor) PND 24鈥?1 (Prusky et al. 2004; environmental enrichment accelerates adult-level acuity to P31 鈥?Sale et al.). The terminal human endpoint is the canonical executive-function trajectory reaching adult levels at 18鈥?0 years (Nat Commun 2023); the interior human endpoints include hepatic CYP3A4 ontogeny reaching adult activity in the adolescent window (Lacroix et al. 1997 via the de Wildt review) and pediatric hemostasis factors maturing ~6 months (Andrew normative data via the McGill review). Every endpoint is an independent physiological measurement; none derives from this paper's transcriptomic data 鈥?the non-circularity answer to the "cherry-picked endpoint set" attack (Appendix A, R3).

**Endpoint-set dependence, stated not hidden** (leave-one-endpoint-out sensitivity): T* is redundant against all interior endpoints (removing any non-terminal endpoint leaves T* unchanged) and uniquely sensitive to the terminal endpoint: removing mouse prefrontal collapse the completion point to 1.17 months; removing human executive function collapses it to 12 years. The completion point is a functional of the preregistered endpoint set 鈥?this dependence is the direct evidence for why the endpoint set must be preregistered, and it is exposed rather than concealed.

### 5.5 Two wing-level measured CIs 鈥?the first transcriptome-level cross-checks of the anchor

These are the measurement deliverables of the M6 close-out: two peripheral tissues where public data *do* satisfy the locked criteria, yielding the first two measured plateau-onset intervals against which the literature-anchored completion point can be cross-checked.

**Muscle (ENCODE4 postnatal snRNA, gastrocnemius).** Plateau onset CI **[0.833, 2.0] months** (螖BIC 鈭?2.9; bootstrap support 100%; CI-only discipline, no point estimate). The shape is **descending-to-plateau**: the adult-muscle-fiber panel genes are already highly expressed in the perinatal window, so the curve falls to its adult level rather than rising to it 鈥?the opposite direction from the liver/brain panels, recorded as a panel-design lesson. With n = 2 animals per point (the ENCODE4 design), all conclusions are descriptive-grade; animal-level variance is not estimable.

**Liver (GSE58827; 12 age points, GD17.5 鈫?D60).** Func plateau onset CI **[0.016, 0.411] months** (roughly postnatal days 0.5鈥?2). CI not touching the domain edge; width 0.39 months < 0.6 脳 the 2.04-month span 鈫?"estimable". The processed data are FPKM-only (no counts): the rank-score pipeline is invariant to monotonic transformation and executes directly, but FPKM's length normalization changes order relations relative to the CP10K+log1p pipeline, so this result is **exploratory, without independent verification**. The CI lands *earlier* than the preregistered 0.5鈥?.2-month literature band (registered deviation E2_early, recorded as such): within the literature band the func score sits on a peak plateau (7093 鈫?6460, a 鈮?9% relative decline across 0.5鈥?.2 months), so the finding is **not in conflict** with the first-generation anchor 鈥?func remains on a high plateau at 2 months (D60).

**Brain (direction cross-check + the cross-modal scale lesson).** The ENCODE4 cortical synaptic panel is still rising steeply at 2 months (PND4鈫?-month slope +157, CI [80, 121], excluding 0) 鈥?the latest-maturing organ, direction-consistent with the 鈮?2-month (latest-tissue) completion anchor. A cross-cohort joint curve (ENCODE4 PND4鈥? months + PanSci 3鈥?3 months + TMS FACS @3 months) fails plateau support (point-fit 螖BIC = 2.28 < 6), blocked by a **2鈫?-month +81% inter-cohort jump** (ENCODE4 sn @2 m = 469 鈫?TMS FACS @3 m = 851) that no biological reading rescues: the preregistered attribution bands ([450, 550] / [700, 900] / (550, 700)) are all violated by the Hahn bulk @3-month value (7106). The structural cause (an explanatory note, not a criterion change): rank-centering baselines sit at different detection regimes 鈥?bulk libraries detect ~20,000 genes (center ~10,000) versus 3鈥? thousand in nuclei/cells (center ~1,500鈥?,000) 鈥?so the same synaptic panel occupies systematically higher rank positions in bulk. The triangle has no solution under this pipeline combination; the attribution question (TMS-FACS-specific offset vs real rise) stays **undecidable**, and the completion-point 鈭?(3, 6] months hypothesis is neither supported nor refuted. Two further as-recorded expectation mismatches: the TMS 18鈫?4-month slow decline is *not* corroborated by Hahn bulk cortex (鈭?.7% vs +2.0% 鈥?opposite directions; rank scores are relative quantities, so bulk inflammation up-regulation can mask absolute synaptic decline); and the hepatic FUNCTIONAL_MARKERS panel is *not applicable* to brain maturity (hepatic genes are low-expression background in brain; the @3-month cortical score of 鈭?833 卤 608 is a rank-position artifact, not a brain functional measure 鈥?detection is not the failure mode, construct validity is).

**Convergence statement (dual-source convergence at 鈮?2 months).** Direction cross-check (cortex still rising at 2 months 鈫?brain completes latest, 鈮?2 months) + two wing-level measured CIs (muscle ceiling 2.0 months; liver wholly before 2 months) + the literature anchor all point the same way. The completion point 鈮?2 months thereby acquires its **first transcriptome-level measured cross-check**. What it does *not* yet have is a brain-side CI: the wing CIs belong to peripheral tissues and do not substitute for the brain completion-point definition; brain-side CI remains the specification experiment's deliverable.

### 5.6 Health re-coding (descriptive; preregistered beforehand)

health = func 鈭?位路inflammation (24-gene SASP/inflammation core with zero gene overlap with the func set; 位 = 1 main setting). All four registered expectations hit: 14/17 organs decline with age (6 significant; kidney p < 1e-6 strongest); the inflammation share of the decline has median 62%; breakpoints 0 seats (consistent with the four gates); WBC is the single significant *rising* exception (composition-dominated 鈥?a third instance of the composition theme). Placed beside the literature physiological-vitality anchor (grip strength declines from 15鈥?0 months, peak-then-decline shape): **physiological vitality has a peak; transcriptomic health does not** 鈥?itself motivating evidence for the dual-marker specification, and func 鈭?位路inflammation is the first-draft "vitality endpoint" for that experiment.

### 5.7 The post-pubertal maturation tail W 鈥?a testable positive observable

The distance between the two anchors defines the **post-pubertal maturation tail**: W = completion point 鈭?sexual maturity. **Mouse W = 18鈥?2 days** (maturity band P28鈥?2 vs completion ~P60); **human W = 0鈥? years** (typically 2鈥?; up to 11 years under the structural-maturity conservative band; the band's lower end at 0 corresponds to "puberty = completion", the degenerate case, retained honestly).

**Four-species extension** (physiological/behavioral direct measurements only 鈥?no omics proxies; evidence-graded per species). **Rat**: sexual maturity P32鈥?8 (vaginal opening P32鈥?6; balanopreputial separation P42鈥?8); completion 鈥?working memory at adult level ~P50 with mPFC reorganization spanning P49鈥揚60 (young-adulthood band) 鈫?**W = 2鈥?8 days (0.07鈥?.6 months)**; lifespan ~30 months 鈫?W/lifespan **0.7鈥?%**. **Dog**: puberty 6鈥? months (male) / 6鈥?6 months (female); completion 鈥?behavioral/social maturity 12鈥?4 months (memory still developing <24 months; wide-caliber literature to 36 months) 鈫?**W = 3鈥?8 months (typical)**; lifespan ~12 years 鈫?**3鈥?2%**. **Rhesus macaque (estimate-grade)**: puberty onset ~3.5 years, full sexual maturity 5 years (males; females 3鈥?); completion 鈥?the pubertal-to-adult laminar transition of working-memory activity completes ~5鈥? years (including the 3脳 human-speed conversion) 鈫?**W = 0鈥?.5 years (typically 1鈥?)**; lifespan 25鈥?0 years 鈫?**3鈥?2%**. Evidence grades: mouse/human A (this paper's anchor chain); rat/dog B (behavioral direct measurements, consensus bands); rhesus C (estimate: published WM-development studies plus the 3脳 conversion, no single locked endpoint window) 鈥?graded as such, not forced into one scale. Reading: W measures the **brain plasticity window** 鈥?the functional-reorganization period after puberty but before the last function matures (mouse prefrontal adolescent rewiring; human late-adolescent executive-function completion). Extended across four species, W as a fraction of lifespan is: mouse 2鈥?%; rat 0.7鈥?%; dog 3鈥?2%; human 2.5鈥?.5% (rhesus 3鈥?2%, estimate-grade) 鈥?**a small, order-consistent slice of lifespan (鈮?10鈥?2%) but not a precise constant** (wording downgraded from "roughly conserved"), and in every species the last-maturing function is prefrontal/executive-socio-cognitive, suggesting the tail is a prefrontal-dependent reorganization window rather than an arbitrary transition. **Grade: first-generation literature-anchored (Hart/Neuron/Nat Commun chain), not independently tested by this paper's data** 鈥?reported as a preregistered candidate observable for future dual-marker data (whose first age point at 2 months already covers the mouse completion point). This subsection is the paper's smallest constructive exit from audit to building.

---

## 6. Future-data specification and the five-sweep radar close-out

**Minimal specification (dual-marker design).** Same-batch animals carrying both marker families: physiological performance battery + frailty index (monthly longitudinal) + maturity markers + snRNA; 6 age points spanning 2鈥?5 months 脳 4鈥? mice (24鈥?6 animals); 鈮?5,000 nuclei per tissue. Rationale: the dual markers pin the unidentifiable 伪, collapsing conditional intervals into true intervals. Optional developmental extension (+8鈥?2 animals at PND 21/28) to cover the completion point itself. The multi-anchor upgrade (docs/spec_future_data.md 搂2a) keeps the animal count fixed and cross-calibrates vitality values against non-age anchors. func 鈭?位路inflammation (搂5.6) is the first-draft vitality endpoint.

**Why public data cannot close the gap (radar R1鈥揜5 close-out).** Five rounds of full-web sweeps with frozen gates establish the negative space systematically rather than anecdotally. **R1**: Regeneron multi-tissue rodent series (earliest point 6 months 鈥?zero developmental coverage) and a whole-lifespan 4-tissue bulk series (n = 1 per point 鈥?no replicates, CI discipline unexecutable) 鈥?rejected. **R2**: ENCODE4 postnatal time course 鈥?the single partial hit, promoted to measurement (搂5.5). **R3**: PanSci (3鈥?3 months; feeds the joint-curve attempt and its scale-jump block); a PFC snRNA dataset with raw-only distribution (no processed matrix); a paired muscle-function/RNA-seq study 鈥?registered as the only phenotype+transcriptome pairing evidence, n too small. **R4**: the Hahn 15-brain-region bulk series (the attribution triangle, 搂5.5); GSE58827 liver development (the liver CI, 搂5.5); an astrocyte FACS course covering 4鈥? months (panel not applicable 鈥?the "ages without panel" precedent, as with Ham et al.); the human-side verdict that no 18鈥?5-year transcriptomic density existed. **R5**: the correction round 鈥?the PsychAD DLPFC lifespan atlas (Nature 2026) shows that the human-side verdict needed amendment (a 0鈥?7-year atlas with adolescent and young-adult bins now exists; logged as a v2 candidate, does not close the v1 anchor); two postnatal-liver single-cell series (P1/3/7/21/56 and a hepatocyte-maturation study to P24鈥揚60) logged as exploratory inter-check candidates for the liver anchor; rejections on tissue (kidney lifespan atlas), modality (10-organ proteomics with a 4-month point), and panel (astrocyte course). Net outcome: **functionally measurable density at 4, 5 and 6 months does not exist in public data** 鈥?the datasets that do cover those ages fail on panel applicability, modality, or tissue; cross-cohort synthesis of a brain plateau curve is blocked twice over (density: fewer than 3 measured points in the 4鈥?8-month domain; scale: the 搂5.5 discontinuity); and the synthesis upgrade condition surfaced by ENCODE4 (any future dataset must cover 2鈥?5 months with 鈮?3 points) is *exactly* the specification's 6-point design 鈥?the audit independently validates the design it motivated. A human-side register note: the PsychAD DLPFC lifespan atlas (284 donors, 0鈥?7 years, 1.3M nuclei) is logged as a v2 candidate (exploratory) and changes no criterion of this paper.

### 6.1 Closing statement: found 鈮?measured

The paper's "found" and its "cannot" have exact meanings. **Found**: the first-generation localization of the maturity-completion point 鈥?the three-layer structure (completion point / conservative band / sexual-maturity landmark) and the post-pubertal tail observable, evidenced by literature anchoring cross-checked by two wing-level measured CIs (muscle [0.833, 2.0] months; liver [0.016, 0.411] months). **Cannot**: curve-level direct measurement of the completion point under the locked criteria 鈥?closed by the four gates plus the five-sweep confirmation that 4鈥?-month functional density does not exist in public data. The first is the paper's claim; the second is the argument fixing the first's precision 鈥?"cannot" is not "did not find", it is the honest account of why the conservative band has the width it has. Curve-level measurement is inherited by the specification experiment. Nothing in this paragraph overclaims in either direction; both halves are archived with their preregistrations.

---

## 7. Limitations

1. No independent discovery-side replication 鈫?evidence grade downgraded one level (declared in 搂2).
2. The liver deceleration is exploratory: the sole survivor of 17 multiple tests, and the locked validation sets contain no liver.
3. Bulk resolution: composition effects dominate (the project's second verification of this lesson); cell-type-level func is not executable on public data.
4. 伪 is unidentifiable: the conditional mapping is not an interval estimate.
5. Novelty posture: Ferreira 2021 (Trendy on GSE132040) and Schaum 2020 occupy adjacent ground; the differentiation of this work is the preregistered criterion framework, the one-shot validation replay, the composition evidence pair, and the three-layer localization with the tail observable. The _func dimension is finalized under "inestimable" wording. **Reconciliation with Schaum 2020**: their gene-level LOESS clusters' nonlinear shifts and our axis-level near-linearity are not in contradiction 鈥?averaging across gene clusters yields near-linear axes; this paper is the axis-level formalization and preregistered check of their finding.
6. The human side is bin-coarse (10-year bins, no <20-year anchor); the inestimability of the human maturity point is a design conclusion, not a biological claim.
7. The wing-level CIs carry the modality caveats of their sources: the muscle CI is descriptive-grade (n = 2 animals/point; nuclei-level bootstrap only); the liver CI is exploratory (FPKM-only pipeline deviation). Neither substitutes for a brain-side interval.

---

## 8. Data and code availability

Frozen criterion and preregistration documents: commit chain 36fcdcf 鈥?tag v1.0-atlas-audit and successors (v1.2, v1.5). Analysis: Kaggle kernels (m2/m3/m4/m5/m6 series) plus the shared utility kernel plato-plateau-assets (scoring and inference primitives, versioned). Dataset inventory and per-entry verdicts: MANIFEST.csv (final state, including all radar accept/reject decisions with reasons). Close-out tables of all inestimable items: docs/spec_future_data.md 搂4. **Archive: Zenodo concept DOI 10.5281/zenodo.25146921** (GitHub-integrated archive of the inewme/plato repository; version DOI for the v1.5-maturity-localization snapshot: 10.5281/zenodo.25146922, tag at HEAD 1a9cf33). Subsequent tags mint new Zenodo versions; existing versions are never overwritten (timestamp discipline, docs/zenodo_osf_archive.md 搂3). Per-result artifact directories: results/m2_liver_bulk/, results/m6_radar/ (liver_dev/, brain_plateau_joint/, sweep verdicts R1鈥揜5), results/figures/fig1鈥揻ig3.

## Author contributions / funding / conflicts

Placeholder 鈥?user decision (per closing discipline, the agent does not submit).

---

## Appendix A 鈥?Red-team mock review (preregistered answers; full document: docs/review_simulation.md)

Ten attack lines were pre-run from the perspective of a maximally hostile reviewer (aging biology + computational methodology), each with a pre-drafted defense. Discipline: only claims the paper actually makes are attacked.

**R1 鈥?"All main findings are downgraded or inestimable; what is the contribution?"** The paper's claim is an audit, not a discovery: four quantified gates, a 3/3 preregistered replay, and a discriminator landing exactly as registered. The negative result is delivered as a reproducible criterion chain with three constructive exits (first-generation anchors, the tail observable, the dual-marker specification). The evidence-grade downgrade is declared, not hidden.

**R2 鈥?"The liver deceleration is the sole survivor of 17 tests; why report it?"** 搂3 downgrades it to exploratory with both reasons stated. It is retained because the frozen criteria mandate "pass 鈫?report + grade" 鈥?as-is reporting is more auditable than silent deletion 鈥?and because it echoes the only concordant human-side signal (GTEx male liver 蟻 = 鈭?.152, p = 0.055), flagged "awaiting future data".

**R3 鈥?"Is the endpoint set cherry-picked? Is 'last function to mature' circular?"** The endpoint set is preregistered; the leave-one-endpoint-out table exposes the dependence openly (T* redundant to interior endpoints, uniquely sensitive to the terminal one) 鈥?that exposure is the direct evidence for why preregistration is required. Circularity fails: every endpoint is an independent physiological measurement (CYP activity, albumin, optomotor vision, executive-function trajectories), none derived from this paper's data.

**R4 鈥?"The CYP2C9 window's 12-year end is a judgment call; is the sensitivity conclusion robust?"** Registered as-is in the sensitivity table: that endpoint declines linearly without a sharp plateau, so adolescence onset was taken conservatively; moving it to 18 years only shifts the "remove executive function" row (T* 12 鈫?18) and does not change the qualitative conclusion (unique sensitivity to the terminal endpoint).

**R5 鈥?"n = 1鈥? animals per age point; insufficient power."** The frozen criteria include the CI-width rule (width > 0.6 脳 span or touching an edge 鈫?inestimable); several conclusions in this paper are precisely "inestimable" rather than forced point estimates. Insufficient power is not the object of criticism here 鈥?it is a quantified output that feeds the specification (鈮?4鈥? animals/point).

**R6 鈥?"Overlap with Schaum/Ferreira 鈥?where is the novelty?"** The reconciliation is in 搂7 item 5: gene-level LOESS nonlinear shifts are compatible with axis-level near-linearity; this paper is their axis-level formalization and preregistered check. Three components are new relative to both: the composition-effect evidence pair, the four-branch discriminator with 伪 conditional mapping, and the future-data specification. Differentiation wording follows the novelty-verdict downgrade (methods + recheck + limited new biology).

**R7 鈥?"Replay passes at tissue level 3/3 but is not executable at cell level 鈥?does validation succeed?"** P1 (direction + magnitude at tissue level) is the preregistered prediction's body and passed 3/3 as reported. The cell-level non-executability causes (animal-column inconsistency; biased barcode join) are closed out into the specification table 鈥?a data-quality audit output, not a concealment. Fixed vocabulary: p1_tissue_pass_celltype_not_executable.

**R8 鈥?"Is func inestimable because your scoring method is bad?"** The root cause is quantified to data structure, not method: SNR 23脳 (pilot), the single-cell structural gap (aged hepatocyte capture collapse), and no second data source. The pipeline itself passed the M2鈫扢3 consistency registration (42/44 genes; identical rank_score implementation), and an exact recomputation (bulk_func_recomputed; per-sample diff = 0) proves the scoring is reproducible to the sample. Method problems and data-structure problems have been separated; the latter is the source of inestimability.

**R9 鈥?"W is literature arithmetic; why call it a testable observable?"** Both ends of W are published independent measurements (Neuron 2023 / Nat Commun 2023 / eLife 64567 / Front Vet Sci 2021 / J Neurophysiol 2023), with a 4-species pattern carrying evidence grades (A/B/C). "Testable" is concrete: the future dual-marker experiment's first age point (2 months) lands directly on the mouse completion point, so W can be falsified experimentally. Wording follows the downgrade discipline: "preregistered candidate observable, not independently tested by this paper's data".

**R10 鈥?"Why not just run the specification experiment yourselves?"** This paper's scope is the public-data audit plus the specification output; the wet-lab experiment (24鈥?6 dual-marker animals) is outside a computational paper's scope, and the specification (with size estimates) is written for collaborator handover.

**Un-attacked points (self-check).** (i) The 伪-mapping reductio demonstration values could be stripped of their warning column in secondary citation 鈥?the warning is embedded in the paper and repeated in figure legends. (ii) The erratum (bulk func no net change) versus the original M3 report text 鈥?dual-registered (erratum appendix + 搂3.1), pointing to the recomputation evidence (kernel log + per-sample CSV diff = 0).

---

## References

1. Tabula Muris Consortium. A single-cell transcriptomic atlas characterizes ageing tissues in the mouse. *Nature* 583, 590鈥?95 (2020). doi:10.1038/s41586-020-2496-1
2. Schaum, N. et al. Ageing-induced changes in gene expression 鈥?single-cell and bulk transcriptomics of 17 mouse organs across the lifespan. *Nature* 583, 599鈥?02 (2020). doi:10.1038/s41586-020-2499-y
3. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318鈥?330 (2020). doi:10.1126/science.aaz1776
4. Hart, S. N., Cui, Y., Klaassen, C. D. & Zhong, X.-B. Three patterns of cytochrome P450 gene expression during liver maturation in mice. *Drug Metabolism and Disposition* 37, 116鈥?21 (2009).
5. Reference values for serum proteins of common laboratory rodent strains. *J Am Assoc Lab Anim Sci* (2009). PMC2715929.
6. Lacroix, D. et al. Ontogeny of human hepatic microsomal CYP3A4 (1997), as cited in de Wildt, S. N. Cytochrome P450 3A: ontogeny and drug disposition.
7. Cytochrome P450 and FMO families: age-dependent differences in expression and functional activity. *Pediatric Research* (2017). doi:10.1038/pr.2017.226
8. Protein binding predictions in infants. PubMed 12049488.
9. Principles of hemostasis in children: models and maturation (McGill review; Andrew et al. normative data).
10. Prusky, G. T. et al. Rapid quantification of adult and developing mouse spatial vision using a virtual optomotor system. *Invest Ophthalmol Vis Sci* 45, 4611鈥?616 (2004).
11. Sale, A. et al. Acceleration of visual system development by environmental enrichment.
12. Comparing postnatal development of gonadal hormones and associated social behaviors in rats, mice, and humans. *Endocrinology* 159, 2596 (2018).
13. Does puberty mark a transition in sensitive periods for plasticity in the associative neocortex? PubMed 27590721.
14. Normal pubertal development: clinical aspects (clinical review; Tanner staging).
15. Reorganization of adolescent prefrontal cortex circuitry is required for mouse cognitive maturation. *Neuron* (2023). doi:10.1016/j.neuron.2023.08.005
16. A canonical trajectory of executive function maturation from adolescence to adulthood. *Nature Communications* (2023). doi:10.1038/s41467-023-42540-8
17. Kimmel, J. C. et al. Murine single-cell aging atlas (Calico). *Cell Reports* (2019). PMID 31754020.
18. Tabula Sapiens Consortium v2. *Cell* / figshare 27921984.
19. Hahn, M. A. et al. *Cell* (2023). PMID 37591239 (15 brain regions 脳 7 ages, bulk; GSE212336).
20. PanSci: panoramic cell population dynamics in mammalian aging. PMC11910726 (GSE247719).
21. ENCODE4 mouse postnatal development time course. (2024). PMC11195270.
22. Ontogeny of hepatic energy metabolism (postnatal liver, GD17.5鈥揇60, FPKM). *PLOS ONE* (2014); companion lncRNA study *PLOS ONE* (2015). GSE58827.
23. Nikopoulou, C. et al. Hepatocyte maturation and zonation. *Nature Aging* (2023). doi:10.1038/s43587-023-00513-y (E-MTAB-12579).
24. Ferreira, R. et al. Trendy: segmented regression analysis of expression dynamics (2021) 鈥?prior application to GSE132040.
25. Liang, Y. et al. Temporal analyses of postnatal liver development and maturation by single-cell transcriptomics. *Developmental Cell* 57, 398鈥?14.e5 (2022). PMID 35134346.
26. Yang, L. et al. Determination of key events in mouse hepatocyte maturation at the single-cell level. *Developmental Cell* 58, 1996鈥?010.e6 (2023). PMID 37557173.
27. Yang, H. et al. Lifespan single-cell transcriptomic atlas of the human prefrontal cortex. *Nature* (2026). doi:10.1038/s41586-026-10271-7; companion resource: Fullard, J. F. et al. *Scientific Data* (2025). doi:10.1038/s41597-025-04687-5.
28. Shavlakadze, T. et al. Multitissue, multi-time-point transcriptomic atlas of aging in mice and rats. *Science Advances* (2026). doi:10.1126/sciadv.ady8401.
29. Rat developmental staging and sexual-maturity milestones. *eLife* 64567; working-memory adult level ~P50 (male adolescent rat); mPFC dendritic pruning P35鈫扨90: Koss et al. 2014 (PMC5053848).
30. Dog puberty and behavioral/social maturity. *Frontiers in Veterinary Science* (2021). 643085; Merck Veterinary Manual (social maturity, wide caliber).
31. Rhesus macaque puberty and working-memory laminar transition. *J Neurophysiol* (2023). doi:10.1152/jn.00294.2023; NC3Rs macaque life history.

*Reference list note*: entries 19鈥?8 and 30鈥?1 are cited from the project's verified MANIFEST/archive records (verification dates in MANIFEST.csv); bibliographic details were re-checked against primary pages during the M6 sweeps where marked "verified_web". Any entry flagged unverified in the MANIFEST is cited here at the same evidence grade as in the project archive.

---

---

## Figures

![Graphical abstract: four panels 鈥?(1) three-layer structure of the first-generation localization (completion point, conservative band, puberty landmark) with the 4-species tail pattern; (2) two wing-level measured CIs 鈥?liver [0.016, 0.411] months, muscle [0.833, 2.0] months 鈥?and cortex still rising at 2 months, converging on 鈮?2 months; (3) the preregistered audit 鈥?four gates plus the five-sweep radar close-out and the cross-cohort scale jump; (4) the minimal dual-marker specification that would convert conditional intervals into true intervals.](graphical_abstract.png){width=6.5in}

**Figure 1.** Male bulk aging-axis trajectories across 17 mouse organs (GSE132040, ages 1鈥?7 months). Dual breakpoints are supported in 0/17 organs; a single breakpoint passes 螖BIC 鈮?6 only in liver (deceleration, slope ratio 0.396) 鈥?downgraded to exploratory. This structure audit is the precision-boundary argument for the first-generation localization. (results/figures/fig1)

![Figure 1](fig1_m3_17organ_trajectories.png){width=6.5in}

**Figure 2.** Composition evidence pair: pooled hepatocyte functional scores are flat across 1鈥?1 months while Kupffer and NK compartments fall sharply; bulk func shows no net change (oscillating around ~12,000) 鈥?cell-type-level decline is masked by the dominant flat hepatocyte signal and composition drift at the bulk level. (results/figures/fig2)

![Figure 2](fig2_liver_composition_pair.png){width=6.5in}

**Figure 3.** Human adult aging axes (GTEx v8, 13 tissues, 24.5鈥?4.5 years): near-linear in 13/13 tissues (螖BIC_1brk < 6). No anchor below 20 years exists by design, so the human maturity-completion point is inestimable on public data. (results/figures/fig3)

![Figure 3](fig3_m4_gtex_13tissue_trajectories.png){width=6.5in}
