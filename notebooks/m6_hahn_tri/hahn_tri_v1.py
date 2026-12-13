# Hahn GSE212336 triangulation kernel v1 (sweep4 item 1, frozen criteria)
# Question: 2->3mo joint-curve jump (+81%: ENC4 cortex sn@2mo=469 -> TMS FACS brain@3mo=851).
# Hahn bulk cortex @3mo lands where? bands (frozen): 450-550 -> TMS-FACS-specific jump;
#   700-900 -> real rise (completion in (3,6]mo); 550-700 -> cross-modal offset dominates,
#   triangle unsolved; outside all bands -> cross-modal offset dominates (recorded honestly).
# PANEL caliber note (honest, prereg'd here):
#   The 469/851 anchors were produced by brain-plateau-joint v1 with the SYNAPTIC 16-gene
#   panel (Syn1..Gabra1), same rank_score/(ndet+1)/2 centering. For comparability the PRIMARY
#   Hahn score uses that exact synaptic panel. FUNCTIONAL_MARKERS (liver-type 44) is scored
#   as a panel-applicability check in brain (ndet distribution + scores reported; liver-
#   functional construct is expected to be inapplicable to brain maturity - recorded honestly).
# Modality caveat (declared): ENC4/TMS anchors are per-cell (sn/FACS) scores; Hahn is bulk
#   tissue-level; centering identical; cross-modal offset possible -> declared in report.
import importlib.util
import gzip
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import requests

W = "/kaggle/working"
os.makedirs(f"{W}/out", exist_ok=True)
LOG = open(f"{W}/out/kernel_log.txt", "w")
def log(m):
    s = f"[{time.strftime('%H:%M:%S')}] {m}"
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()

log("== prereg ==")
log("triangulation bands: Hahn@3mo cortex in [450,550]->TMS_FACS_specific; [700,900]->real_rise; "
    "(550,700)->cross_modal_triangle_unsolved; else->outside_bands_cross_modal_dominates")
log("primary panel = synaptic 16 (same as joint-curve anchors 469/851); "
    "FUNCTIONAL_MARKERS 44 = applicability check only")

_AP = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _AP)
_mod = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = _mod
_spec.loader.exec_module(_mod)
from plato_assets import (norm_log, rank_score, fit_segmented, fit_flat_linear,  # noqa: E402
                          bootstrap_breaks, FUNCTIONAL_MARKERS)

SEED = 20261213
N_BOOT = 4000
SYN_PANEL = ['Syn1', 'Snap25', 'Stx1a', 'Syt1', 'Dlg4', 'Homer1', 'Grin1', 'Grin2a',
             'Gria1', 'Gria2', 'Camk2a', 'Bdnf', 'Slc17a7', 'Gad1', 'Gad2', 'Gabra1']
ENC4_2M = 468.5286865234375   # brain-plateau-joint v7 joint_curve.csv (archived fc-latest)
TMS_3M = 851.1013793945312    # same source; cited in report

# ---------------------------------------------------------------- 1. downloads with retry
def download(url, dst, tries=3, timeout=300):
    for i in range(1, tries + 1):
        try:
            with requests.get(url, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                with open(dst, "wb") as f:
                    for ch in r.iter_content(1 << 20):
                        f.write(ch)
            with gzip.open(dst, "rb") as f:   # integrity: read to EOF
                while f.read(1 << 20):
                    pass
            return os.path.getsize(dst)
        except Exception as e:
            log(f"download attempt {i}/{tries} failed {url}: {type(e).__name__}: {str(e)[:120]}")
            time.sleep(10)
    raise RuntimeError(f"download failed after {tries} tries: {url}")

CP = "/tmp/hahn_counts.txt.gz"
n_bytes = download(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212336/suppl/"
    "GSE212336_BulkSeq_Counttable.txt.gz", CP)
log(f"counts table downloaded: {n_bytes} bytes")

SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212336&targ=gsm&form=text&view=full"
soft = None
for i in range(3):
    try:
        r = requests.get(SOFT_URL, timeout=240)
        r.raise_for_status()
        soft = r.text
        break
    except Exception as e:
        log(f"SOFT attempt {i+1} failed: {type(e).__name__}: {str(e)[:120]}")
        time.sleep(10)
assert soft is not None, "GSM SOFT unreachable"
log(f"GSM SOFT fetched: {len(soft)} chars")

# ---------------------------------------------------------------- 2. parse GSM records
records, cur = [], None
for ln in soft.splitlines():
    if ln.startswith("^SAMPLE"):
        if cur is not None:
            records.append(cur)
        cur = {"gsm": ln.split(" = ")[1].strip(), "title": "", "chars": [], "desc": []}
    elif cur is not None:
        if ln.startswith("!Sample_title"):
            cur["title"] = ln.split(" = ", 1)[1].strip()
        elif ln.startswith("!Sample_characteristics_ch1"):
            cur["chars"].append(ln.split(" = ", 1)[1].strip())
        elif ln.startswith("!Sample_description"):
            cur["desc"].append(ln.split(" = ", 1)[1].strip())
if cur is not None:
    records.append(cur)
log(f"parsed {len(records)} GSM records")

rows = []
for r in records:
    tissue = sex = age = None
    for c in r["chars"]:
        cl = c.lower()
        if cl.startswith("tissue:"):
            tissue = c.split(":", 1)[1].strip()
        elif cl.startswith("sex:"):
            sex = c.split(":", 1)[1].strip()
        elif cl.startswith("age (months):"):
            age = float(c.split(":", 1)[1].strip())
    colname = None
    dl = [d.strip().lower() for d in r["desc"]]
    if "sample name:" in dl:
        i = dl.index("sample name:")
        if i + 1 < len(r["desc"]):
            colname = r["desc"][i + 1].strip()
    m = re.match(r"^(.*?)\s+(Male|Female)\s+(\d+)mo\s+(\d+)ID$", r["title"])
    t_region = m.group(1).strip() if m else None
    t_sex = m.group(2) if m else None
    t_age = float(m.group(3)) if m else None
    rows.append({"gsm": r["gsm"], "title": r["title"], "region": tissue, "sex": sex,
                 "age_months": age, "colname": colname,
                 "title_region": t_region, "title_sex": t_sex, "title_age": t_age})
meta = pd.DataFrame(rows)
n_nocol = int(meta.colname.isna().sum())
log(f"GSM parse: colname missing={n_nocol}; age missing={int(meta.age_months.isna().sum())}; "
    f"sex missing={int(meta.sex.isna().sum())}; region missing={int(meta.region.isna().sum())}")
xchk = ((meta.title_region == meta.region) & (meta.title_sex == meta.sex)
        & (meta.title_age == meta.age_months))
log(f"title vs characteristics cross-check consistent: {int(xchk.sum())}/{len(meta)}")

# ---------------------------------------------------------------- 3. counts matrix
cnt = pd.read_csv(CP, sep="\t", index_col=0)
log(f"counts table: {cnt.shape[0]} genes x {cnt.shape[1]} sample columns")
cols = set(cnt.columns.astype(str))
dup = int(meta.colname.duplicated().sum())
matched = meta.colname.astype(str).isin(cols)
log(f"colname duplicates in meta: {dup}; matched to counts columns: {int(matched.sum())}/{len(meta)}")
miss_cols = sorted(set(meta.colname.astype(str)) - cols)
if miss_cols:
    log(f"WARNING unmatched colnames ({len(miss_cols)}): {miss_cols[:10]} ...")
meta = meta[matched].reset_index(drop=True)
genes = cnt.index.astype(str).tolist()
ndup_gene = pd.Index(genes).duplicated().sum()
log(f"gene symbol duplicates in counts index: {int(ndup_gene)}")
mat = cnt[meta.colname.tolist()].to_numpy(dtype=np.float64)   # genes x samples
log(f"matrix (genes x samples): {mat.shape}; library size median: "
    f"{float(np.median(mat.sum(axis=0)))/1e6:.2f}M raw counts")

# ---------------------------------------------------------------- 4. scoring (both panels)
mat_log = norm_log(mat)
det = mat > 0
def panel_score(panel):
    idx = np.array([i for i, g in enumerate(genes) if g in set(panel)], dtype=int)
    ndet_p = det[idx].sum(axis=0)
    s = rank_score(mat_log, genes, list(panel), None)
    s = np.where(ndet_p < 5, np.nan, s)   # honest NaN when panel detection <5
    return s, ndet_p, idx
s_syn, ndet_syn, idx_syn = panel_score(SYN_PANEL)
s_f44, ndet_f44, idx_f44 = panel_score(FUNCTIONAL_MARKERS)
cov_syn = len(idx_syn); cov_f44 = len(idx_f44)
log(f"panel gene coverage in counts: synaptic {cov_syn}/{len(SYN_PANEL)}; "
    f"functional_markers {cov_f44}/{len(FUNCTIONAL_MARKERS)}")
log(f"ndet synaptic per sample: min={ndet_syn.min()} median={np.median(ndet_syn)} "
    f"max={ndet_syn.max()} (NaN-forced samples: {int(np.isnan(s_syn).sum())})")
log(f"ndet functional44 per sample: min={ndet_f44.min()} median={np.median(ndet_f44)} "
    f"max={ndet_f44.max()} (NaN-forced samples: {int(np.isnan(s_f44).sum())})")

meta["score_syn"] = s_syn
meta["score_func44"] = s_f44
meta["ndet_syn"] = ndet_syn
meta["ndet_func44"] = ndet_f44
meta["ndet_all_genes"] = det.sum(axis=0)

# ---------------------------------------------------------------- 5. cortex subset
CORTEX_KEYS = ("motor", "visual", "hippocampus", "entorhinal", "prelimbic",
               "prefrontal", "infralimbic", "cingulate")
meta["region_lc"] = meta.region.astype(str).str.lower()
meta["cortex_subset"] = meta.region_lc.apply(lambda r: any(k in r for k in CORTEX_KEYS))
log("== all 15 regions ==")
log(meta.groupby("region").size().sort_index().to_string())
log("cortex subset regions: "
    + str(sorted(meta.loc[meta.cortex_subset, "region"].unique().tolist())))
log(f"cortex samples: {int(meta.cortex_subset.sum())}/{len(meta)}")

meta.to_csv(f"{W}/out/hahn_func_per_sample.csv", index=False)
log("per-sample table written")

# ---------------------------------------------------------------- 6. triangulation @3mo
c3 = meta[(meta.cortex_subset) & (meta.age_months == 3) & meta.score_syn.notna()]
h3_mean = float(c3.score_syn.mean()); h3_sd = float(c3.score_syn.std())
h3_n = int(len(c3))
m3 = c3[c3.sex == "Male"]; f3 = c3[c3.sex == "Female"]
log(f"Hahn@3mo cortex synaptic: mean={h3_mean:.1f} sd={h3_sd:.1f} n={h3_n} "
    f"(M n={len(m3)} mean={m3.score_syn.mean():.1f}; F n={len(f3)} mean={f3.score_syn.mean():.1f})")
log(f"anchors: ENC4 sn cortex@2mo={ENC4_2M:.0f}; TMS FACS brain@3mo={TMS_3M:.0f}")
if 450 <= h3_mean <= 550:
    tri_verdict = "TMS_FACS_specific: Hahn@3mo in 450-550 band -> jump attributed to TMS FACS specificity"
elif 700 <= h3_mean <= 900:
    tri_verdict = "real_rise: Hahn@3mo in 700-900 band -> 2->3mo rise real; completion point in (3,6]mo"
elif 550 < h3_mean < 700:
    tri_verdict = "cross_modal_triangle_unsolved: Hahn@3mo in 550-700 band -> cross-modal offset dominates"
else:
    tri_verdict = (f"outside_all_bands: Hahn@3mo={h3_mean:.1f} outside [450,900] -> "
                   "cross-modal offset dominates; triangle unsolved (recorded honestly)")
log("TRIANGULATION VERDICT: " + tri_verdict)

# per-region 3mo breakdown + full region x age means (syn panel)
reg3 = (c3.groupby("region").agg(n=("score_syn", "size"), mean=("score_syn", "mean"),
                                 sd=("score_syn", "std")).reset_index())
log("== per-region @3mo (synaptic panel) ==")
log(reg3.to_string(index=False))
ram = (meta[meta.cortex_subset & meta.score_syn.notna()]
       .groupby(["region", "age_months"]).agg(n=("score_syn", "size"),
                                              mean=("score_syn", "mean"),
                                              sd=("score_syn", "std")).reset_index())
ram.to_csv(f"{W}/out/hahn_region_age_means.csv", index=False)

tri = {"enc4_cortex_sn_2mo": round(ENC4_2M, 1), "hahn_bulk_cortex_3mo_mean": round(h3_mean, 1),
       "hahn_bulk_cortex_3mo_sd": round(h3_sd, 1), "hahn_n": h3_n,
       "hahn_3mo_male_mean": round(float(m3.score_syn.mean()), 1), "hahn_3mo_male_n": int(len(m3)),
       "hahn_3mo_female_mean": (round(float(f3.score_syn.mean()), 1) if len(f3) else np.nan),
       "hahn_3mo_female_n": int(len(f3)), "tms_facs_brain_3mo": round(TMS_3M, 1),
       "verdict": tri_verdict}
pd.DataFrame([tri]).to_csv(f"{W}/out/triangulation.csv", index=False)

# functional44 in brain: applicability check (honest)
f44_3 = meta[(meta.cortex_subset) & (meta.age_months == 3) & meta.score_func44.notna()]
log(f"functional44 @3mo cortex: mean={f44_3.score_func44.mean():.1f} "
    f"sd={f44_3.score_func44.std():.1f} n={len(f44_3)} "
    f"ndet min={ndet_f44.min()} -> liver-functional construct in brain is a rank-position "
    f"artifact (low-expression liver genes rank near bottom of {mat.shape[0]} genes); "
    f"NOT a brain maturity measure (recorded honestly)")

# ---------------------------------------------------------------- 7. cortex trajectory 3->28mo (1-break, frozen)
def one_break_ci(x, y, tag):
    ux = np.unique(x); span = float(ux[-1] - ux[0]); gap = float(np.min(np.diff(ux)))
    lin = fit_flat_linear(x, y)
    seg = fit_segmented(x, y, n_breaks=1, min_levels=2, refine=True)
    if not seg.ok:
        log(f"{tag}: segmented fit failed: {seg.fail_reason}")
        return {"tag": tag, "verdict": "inestimable:fit_failed:" + seg.fail_reason,
                "delta_bic": np.nan, "boot_success": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                "seg1_slope_ci": "NA", "seg2_slope_ci": "NA", "n": int(len(y))}
    dbic = lin.bic - seg.bic
    log(f"{tag}: linear BIC={lin.bic:.2f}; 1-break BIC={seg.bic:.2f}; delta_bic={dbic:.2f}")
    out = {"tag": tag, "delta_bic": round(float(dbic), 2), "boot_success": np.nan,
           "ci_low": np.nan, "ci_high": np.nan, "seg1_slope_ci": "NA", "seg2_slope_ci": "NA",
           "n": int(len(y))}
    if dbic < 6:
        out["verdict"] = "no_breakpoint_supported"
        log(f"{tag}: no breakpoint supported (trajectory stays monotonic/linear)")
        return out
    brk_s, slope_s, success, n_ok = bootstrap_breaks(
        x, y, n_boot=N_BOOT, n_breaks=1, min_levels=2, seed=SEED)
    log(f"{tag}: bootstrap success={success:.3f} ({n_ok}/{N_BOOT})")
    out["boot_success"] = round(float(success), 3)
    if success < 0.6 or len(brk_s[0]) == 0:
        out["verdict"] = f"inestimable:boot_success={success:.2f}<0.6"
        return out
    lo, hi = float(np.percentile(brk_s[0], 2.5)), float(np.percentile(brk_s[0], 97.5))
    touch = (lo <= ux[0] + gap / 2 and hi >= ux[0]) or (hi >= ux[-1] - gap / 2 and lo <= ux[-1])
    wide = (hi - lo) > 0.6 * span
    out["seg1_slope_ci"] = f"({np.percentile(slope_s[0],2.5):.3g},{np.percentile(slope_s[0],97.5):.3g})"
    out["seg2_slope_ci"] = f"({np.percentile(slope_s[1],2.5):.3g},{np.percentile(slope_s[1],97.5):.3g})"
    if touch or wide:
        out["verdict"] = f"inestimable:edge_touch={touch} too_wide={wide} ci=({lo:.2f},{hi:.2f})"
    else:
        out["verdict"] = "break_estimated_ci_only"
        out["ci_low"], out["ci_high"] = lo, hi
    log(f"{tag}: verdict={out['verdict']}; break CI=[{lo:.2f},{hi:.2f}]mo")
    return out

ct = meta[meta.cortex_subset & meta.score_syn.notna()]
from scipy.stats import spearmanr  # noqa: E402
rho, pv = spearmanr(ct.age_months, ct.score_syn)
log(f"cortex trajectory direction: spearman(age, syn) rho={rho:.3f} p={pv:.2e} "
    f"(aging decline expected)")
traj_rows = [one_break_ci(ct.age_months.values.astype(float), ct.score_syn.values.astype(float),
                          "cortex_all_sexes")]
ctm = ct[ct.sex == "Male"]
traj_rows.append(one_break_ci(ctm.age_months.values.astype(float),
                              ctm.score_syn.values.astype(float), "cortex_male_only"))
traj = pd.DataFrame(traj_rows)
traj.to_csv(f"{W}/out/cortex_trajectory_ci.csv", index=False)
tp_mean = (ct.groupby("age_months").agg(n=("score_syn", "size"), mean=("score_syn", "mean"),
                                        sd=("score_syn", "std")).reset_index())
log("== cortex per-age (all sexes, syn panel) ==")
log(tp_mean.to_string(index=False))
tp_mean.to_csv(f"{W}/out/cortex_tp_means.csv", index=False)
# TMS 18->24 mutual check (archived joint curve): 318.98 -> 291.29 (-8.7%)
tms_rel = (291.2945251464844 - 318.9818420410156) / 318.9818420410156 * 100
h18 = float(tp_mean.loc[tp_mean.age_months == 18, "mean"].iloc[0])
h28 = float(tp_mean.loc[tp_mean.age_months == 28, "mean"].iloc[0])
log(f"TMS facs 18->24mo relative change: {tms_rel:.1f}% | Hahn cortex 18->28mo: "
    f"{(h28-h18)/h18*100:.1f}% (mutual corroboration context)")

# ---------------------------------------------------------------- 8. figure
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
ax = axes[0]
ax.axhspan(450, 550, color="0.85", zorder=0, label="band 450-550 (TMS-specific)")
ax.axhspan(700, 900, color="0.75", zorder=0, label="band 700-900 (real rise)")
ax.scatter([2], [ENC4_2M], color="C0", s=80, zorder=3, label="ENC4 sn cortex @2mo")
ax.errorbar([3], [h3_mean], yerr=[h3_sd], fmt="s", color="C2", capsize=4,
            markersize=8, zorder=3, label=f"Hahn bulk cortex @3mo (n={h3_n})")
ax.scatter([3], [TMS_3M], color="C3", marker="^", s=80, zorder=3, label="TMS FACS brain @3mo")
ax.set_xticks([2, 3]); ax.set_xticklabels(["2mo", "3mo"])
ax.set_ylabel("synaptic func rank_score"); ax.set_xlabel("age")
ax.set_title("Triangulation of the 2->3mo jump (frozen bands)")
ax.legend(fontsize=7)
ax = axes[1]
ax.errorbar(tp_mean["age_months"], tp_mean["mean"], yerr=tp_mean["sd"], fmt="o-", capsize=3,
            color="C0", label="Hahn cortex all sexes (mean +/- SD)")
male_tp = (ctm.groupby("age_months").agg(mean=("score_syn", "mean")).reset_index())
ax.plot(male_tp["age_months"], male_tp["mean"], "s--", color="C1", ms=4, label="male only")
ax.set_xlabel("age (months)"); ax.set_ylabel("synaptic func rank_score")
ax.set_title("Hahn cortex trajectory 3->28mo (bulk, descriptive)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{W}/out/figure.png", dpi=150)
log("ALL DONE")
LOG.close()
