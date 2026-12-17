# SI 3 — Calico validation replay and GTEx analysis detail tables

**Status**: pre-submission SI item (registered since review round 1 as "Calico/GTEx 细节表"; includes the gene-list counts table that closes the pre-submission completion item registered at the manuscript's per-gene analysis section). All tables reproduce existing frozen artifacts verbatim — no re-analysis.

## 1. Calico one-shot validation replay (GSE132901; §4)

Source artifact: [results/m5_calico/calico_locked_predictions.csv](../../../results/m5_calico/calico_locked_predictions.csv). The replay analyzed the validation set exactly once under the pre-registered predictions; cell-level replay is recorded as not-executable (animal metadata unreliable) rather than silently dropped.

| Prediction | Verdict | Detail (registered note) |
|---|---|---|
| P1 whole-tissue up-regulation | **PASS all tissues** | kidney/lung/spleen young→old mean: −116→262 / 344→466 / −157→223 rank units, all old > young (n_up = 3, n_down = 0, 3 main cell types; RAW.tar canonical aggregation) |
| P1 cell-type-level up-regulation | **not executable — recorded as such** | GSE132901 animal column biologically inconsistent (IDs 1/3 each appear in two age groups; the v10 cluster-level 16-down/8-up result is void); barcode join rate 0.03–0.90 biased; naming-level cell-type labels unavailable |
| P2 no change point in the young adult window | recorded by design | replay design: prediction registered before opening the validation data; "no change point" is the expected-replay reading |
| P3 technical-replicate merge | executed | 42 h5 libraries → 21 animal × tissue units (2 libraries merged per unit) |

Tissue-level PASS 3/3, cell-level not-executable — both recorded (§4). The replay is a one-shot consistency check of the discovery pipeline, not an independent replication (§7 item 1).

## 2. GTEx v8 per-tissue verdicts (13 tissues, bins 24.5–74.5 y; §5.2)

Source artifact: [results/m4_gtex/m4_gtex_verdicts.csv](../../../results/m4_gtex/m4_gtex_verdicts.csv). Per-sample fits within bins (BIN_MIN_N = 3; kidney 24.5 bin n = 1 displayed but excluded). ΔBIC convention: bulk module, BIC(linear) − BIC(structure); pass at ≥ +6.

| organ | role | n_obs | n_bins | linear slope | ΔBIC (1-brk) | ΔBIC (2-brk) | verdict |
|---|---|---|---|---|---|---|---|
| liver | main | 226 | 6 | −0.081 | −4.7 | −10.1 | near-linear (single-turn 0) |
| lung | main | 578 | 6 | 0.069 | 1.9 | −4.1 | near-linear |
| muscle | main | 803 | 6 | 0.098 | −5.9 | −12.0 | near-linear |
| pancreas | main | 328 | 6 | 0.028 | −0.4 | −5.7 | near-linear |
| spleen | main | 241 | 6 | 0.027 | −2.7 | −7.5 | near-linear |
| heart | main | 432 | 6 | 0.061 | −4.9 | −10.7 | near-linear |
| kidney | main | 84 | 5 | 0.031 | −4.2 | — (2-brk not supported at n_bins = 5) | near-linear |
| brain | main | 255 | 6 | 0.066 | −4.5 | −5.1 | near-linear |
| skin | main | 701 | 6 | 0.019 | 4.0 | −2.3 | near-linear (ΔBIC 4.0 at threshold 4, registered) |
| small_intestine | main | 187 | 6 | −0.173 | 0.5 | −3.1 | near-linear |
| whole_blood | main | 755 | 6 | 0.043 | −1.5 | −7.5 | near-linear |
| adipose_subcut | main | 663 | 6 | 0.060 | 0.1 | −5.1 | near-linear |
| adipose_omentum | main | 541 | 6 | −0.035 | −3.5 | −9.6 | near-linear |

Note: values reproduce m4_gtex_verdicts.csv verbatim (kidney: n_obs 84, 5 usable bins after BIN_MIN_N = 3 at the 24.5 display-only bin). 13/13 near-linear is the delivered verdict; the threshold-sensitivity of this reading (thresholds 4/6/8) is delivered in the manuscript's sensitivity appendix (results/m8_threshold_sensitivity/). GTEx 20–29 vs 30–39 bin sensitivity (24.5→34.5 rising in 11/13 tissues, mean +2.0 rank units) is registered at §5.2.

## 3. Frozen gene-list coverage (GTEx v8; closes the "computed from the frozen lists" completion item)

Source artifact: [results/m4_gtex/m4_gtex_geneset_coverage.csv](../../../results/m4_gtex/m4_gtex_geneset_coverage.csv). The axis2-locked 300-gene panels (docs: plato_assets; AGING_HIGH/AGING_LOW, 300 genes each) were intersected with the GTEx v8 gene universe per tissue:

| geneset | n_total (frozen) | n_found per GTEx tissue |
|---|---|---|
| aging_high | 300 | **267** (uniform across all 13 tissues) |
| aging_low | 300 | **238** (uniform across all 13 tissues) |

These are the values cited in the manuscript (aging_high 267/300, aging_low 238/300). The uniform per-tissue counts reflect the GTEx gene-universe filtering (identical across tissues), not per-tissue biology. Companion per-batch coverage tables exist for the other modules: results/m2_liver_bulk/geneset_coverage.csv, results/m3_atlas_batch/geneset_coverage.csv, results/m3_atlas_liver/geneset_coverage.csv, results/m6_radar/liver_dev/geneset_coverage.csv (the liver-dev table carries the func44 0/42 denominator note: Cyp3a41 absent in GSE58827, Cyp2c44/Cyp3a41 absent in GSE132040 bulk — manuscript gene-count note).

## 4. Checksums and archive linkage

MANIFEST.csv (this directory) is the dataset-level manifest (accessions, verification status, design treatment). Zenodo: concept DOI 10.5281/zenodo.25146921; version DOI 10.5281/zenodo.25146922 (v1.5-maturity-localization snapshot); subsequent tags mint new Zenodo versions. OSF registration: author-side pre-submission action (timestamp-audit recommendation row).
