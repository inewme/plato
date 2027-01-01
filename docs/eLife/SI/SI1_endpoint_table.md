# SI 1 — Endpoint-set table: per-endpoint windows, species, sex handling, literature sources, and T\* contribution

**Status**: pre-submission SI item (registered since review round 1 as "endpoint 表"). Content reproduces and expands the manuscript's Appendix E.1 (source-draft Appendix F.1); criteria, windows, and verdicts are unchanged — this SI adds no new endpoint and changes no number. Full source list: [docs/literature_anchored_interval.md](../../literature_anchored_interval.md) §8. Leave-one-endpoint-out sensitivity: docs/endpoint_sensitivity.md (results/m3_alpha_mapping/endpoint_sensitivity.csv).

## 1. Included endpoints (all four frozen inclusion criteria satisfied)

Frozen inclusion criteria (docs/endpoint_set_protocol.md): (1) direct physiological functional measurement; (2) normative attainment window supported by ≥2 independent anchors; (3) plateau-attainment structure — lifelong-rising or peak-decline quantities excluded (pre-filtering directionality declared in the manuscript, §5.4); (4) species coverage.

| Species | Endpoint | Measurement type | Attainment window (platform) | Sex handling in sources | Evidence grade | Criteria | Source (full citation) | T\* role |
|---|---|---|---|---|---|---|---|---|
| Mouse | hepatic CYP drug-metabolism activity | liver microsomal enzyme activity | PND 15–25 | sources male-rodent-dominant; window read as species-level | B | 1✓ 2✓ 3✓ 4✓ | juvenile-mouse liver micronucleus assay review citing activity assays (PMC5559381); cf. Hart et al. 2009, *Drug Metab Dispos* 37:116–121 (mRNA proxy, day 15–20) | interior (redundant) |
| Mouse | serum albumin | plasma protein concentration | PND 21–35 (~4 weeks) | not sex-stratified in source; species-level | B | ✓ | Zaias et al. 2009, *JAALAS* 48(4):387–390, PMID 19653947 | interior (redundant) |
| Mouse | visual acuity (optomotor) | individual longitudinal optomotor behavior | PND 24–31 (env-enriched group P31) | within-animal longitudinal, both sexes reported | A | ✓ | Prusky et al. 2004, *IOVS* 45:4611–4616; Cancedda et al. 2004, *J Neurosci* 24(20):4840–4848, PMID 15152044 (enrichment P31) | interior (redundant) |
| Mouse | prefrontal/cognitive circuitry (post-pubertal rewiring) | longitudinal imaging; microglia-mediated rewiring | ~P60 (≈ 2 months) | sources cover both sexes; male-stratum inference registered (§7) | B | ✓ | Reorganization of adolescent prefrontal cortex circuitry…, *Neuron* 112(3):421–440.e7 (2024), doi:10.1016/j.neuron.2023.10.024 | **terminal — T\* = ≈ 2 months** (removal collapses T\* to 1.17 months) |
| Human | vitamin-K-dependent coagulation factors | plasma factor levels, normative | FII/VII/IX/X ~6 months; FV/FXIII ~5 days | not sex-stratified; species-level | A/B | ✓ | Andrew et al. 1987, *Blood* 70(1):165–172, PMID 3593964 (normative data) | interior (redundant) |
| Human | serum albumin | plasma protein concentration | birth 75–80% adult → ~1 year | not sex-stratified | B | ✓ | McNamara & Alcorn 2002, *AAPS PharmSci* 4(1):E4, PMID 12049488 | interior (redundant) |
| Human | CYP3A4 activity | post-mortem liver microsomal activity | ~30% adult at 3 mo–1 y → adult ~1–2 y | not sex-stratified in source | B | ✓ | Lacroix et al. 1997, *Eur J Biochem* 247(2):625–634, PMID 9266706 | interior (redundant) |
| Human | CYP2C9 (linear attainment) | liver microsomal expression + activity | linear postnatal attainment; conservatively taken to adolescence onset (0–12 y) | not sex-stratified | B | ✓ (window end is a judgment call, registered in the sensitivity table) | Zane et al. 2018, *Pediatr Res* 83(2):527–535, PMID 28922349 | interior (redundant) |
| Human | visual acuity (optotype/grating) | clinical vision measurement | 3–6 years | not sex-stratified | B | ✓ | Maurer, D. & Lewis, T. L. Visual acuity: the role of visual input in inducing postnatal change. *Clin Neurosci Res* 1, 239–247 (2001); adult values 4–6 y | interior (redundant) |
| Human | executive function (normative trajectory) | multi-dataset normative trajectory | 18–20 years adult level | normative datasets, both sexes pooled | A | ✓ | A canonical trajectory of executive function maturation…, *Nat Commun* (2023), doi:10.1038/s41467-023-42540-8 | **terminal — T\* = 18–20 years** (removal collapses T\* to 12 years) |

**T\* is the functional of the endpoint set**: T\* = sup over endpoint platform-attainment times (§5.4). Leave-one-endpoint-out: removing any **interior** endpoint leaves T\* unchanged; removing a **terminal** endpoint collapses it (mouse prefrontal → 1.17 months; human executive function → 12 years) — endpoint-set dependence stated, not hidden.

## 2. Sexual maturity — the lower-bound landmark (not an endpoint-set member)

Milestone (measurable, cross-species-homologous), used only as the lower-bound anchor of the completion point; in every checked case it precedes the completion point (the deviation concentrates in the brain, §5.4):

| Species | Milestone | Sex | Values | Source |
|---|---|---|---|---|
| Mouse | vaginal opening | female | P29.1 ± 2.4 | Endocrinology 2018;159(7):2596 (peri-pubertal window table); Piekarski et al. 2017, *Brain Res* 1654:123–144, PMID 27590721 |
| Mouse | first estrus | female | P41 ± 2 | same |
| Mouse | preputial separation | male | P36.5 ± 1.1 | same |
| Mouse | **peri-pubertal window (registered)** | both | **female 28–40 d; male 30–40 d** (strain variation to P42) | same |
| Human | Tanner stage V / puberty completion | both | female ~14–16 y; male ~16–18 y; skeletal age ~17 y | Berberoğlu 2009, *J Clin Res Pediatr Endocrinol* 1(4):164–174, PMID 21274291 |

Sexual maturity windows: **mouse 0.9–1.4 months / human 14–18 years** — never promoted to the completion-point definition.

## 3. Derivation of the conservative band ends

- **Mouse band [1.4, 2] months.** Upper end: the terminal endpoint (post-pubertal prefrontal rewiring ≈ P60 ≈ 2 months). **Lower end 1.4 months = P42, the upper edge of the registered peri-pubertal window across sexes and strains (female 28–40 d, male 30–40 d, variation to P42)**: the completion point — realized by a *post-pubertal* process (adolescent rewiring, with cognitive maturation attained after puberty) — cannot precede puberty completion, and the latest registered pubertal milestone is P42 = 1.4 months. The band's residual width therefore carries endpoint-window uncertainty and strain variation, not definition ambiguity; the point estimate ≈ 2 months carries the terminal endpoint.
- **Human band [18, 25] years.** Lower end: executive-function normative attainment (18–20 y). Upper end: the structural-maturity reading (~25 y) — the band's upper end comes from the structural definition variant, disclosed as a judgment-call source (§5.4); admission of the registered band-expansion candidates (myelination termination / epiphyseal closure-peak bone mass) would move the upper end to ~30 years without changing the completion-point definition (Appendix E.2).

## 4. Sex-handling caveat (registered)

The physiological endpoint sources do not, in general, stratify attainment windows by sex; windows are read as species-level. Per-sex endpoint windows are a specification-experiment item (§7 items 7–8: female-side replication; alternative-scheme per-sex fits skipped, U1 deviation ⑥). This SI records the limitation rather than inventing per-sex numbers.
