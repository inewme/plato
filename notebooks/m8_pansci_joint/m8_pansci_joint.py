# PanSci brain joint-curve execution v2 (prereg docs/pansci_prereg.md sections 2-3 verbatim; reopen
# record section 7 committed before push). v1 crashed on a log() kwarg before the scan.
# One-shot automated: stream-scan tar -> metadata auto-match (unmatchable = blocker) -> Step 0 gates ->
# joint fit with source-stratified bootstrap -> artifacts. As-is reporting; deviations logged.
import gzip
import importlib.util
import io
import json
import os
import subprocess
import sys
import tarfile

import numpy as np
import pandas as pd

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)
from plato_assets import norm_log, rank_score  # noqa: E402

# frozen artifact rows (results/m6_radar/encode4_maturity/func_scores.csv, tissue==Cortex, artifact order preserved)
ENC4_CORTEX_ROWS = [
    ('PND_04', 'F', 1, 536.645),
    ('PND_04', 'F', 2, 478.576),
    ('PND_04', 'M', 1, 454.645),
    ('PND_04', 'M', 2, 376.386),
    ('PND_10', 'F', 1, 270.732),
    ('PND_10', 'F', 2, 377.586),
    ('PND_10', 'M', 1, 273.655),
    ('PND_10', 'M', 2, 232.101),
    ('PND_14', 'F', 1, 253.056),
    ('PND_14', 'F', 2, 233.225),
    ('PND_14', 'M', 1, 194.992),
    ('PND_14', 'M', 2, 218.161),
    ('PND_25', 'F', 1, 374.170),
    ('PND_25', 'F', 2, 209.008),
    ('PND_25', 'M', 1, 527.938),
    ('PND_25', 'M', 2, 244.043),
    ('PND_36', 'F', 1, 340.993),
    ('PND_36', 'F', 2, 422.365),
    ('PND_36', 'M', 1, 227.508),
    ('PND_36', 'M', 2, 361.552),
    ('PNM_02', 'F', 1, 329.173),
    ('PNM_02', 'F', 2, 267.054),
    ('PNM_02', 'M', 1, 312.678),
    ('PNM_02', 'M', 2, 433.628),
    ('PNM_18', 'F', 1, 332.085),
    ('PNM_18', 'F', 2, 328.972),
    ('PNM_18', 'M', 1, 559.891),
    ('PNM_18', 'M', 2, 244.679),
    ('PND_10', 'F', 1, 799.397),
    ('PND_10', 'F', 1, 879.750),
    ('PND_10', 'F', 1, 807.431),
    ('PND_10', 'F', 1, 790.960),
    ('PND_10', 'F', 1, 868.036),
    ('PND_10', 'F', 1, 856.136),
    ('PND_10', 'F', 2, 524.529),
    ('PND_10', 'F', 2, 543.782),
    ('PND_10', 'F', 2, 562.936),
    ('PND_10', 'F', 2, 487.932),
    ('PND_10', 'F', 2, 536.757),
    ('PND_10', 'F', 2, 580.368),
    ('PND_10', 'M', 1, 787.151),
    ('PND_10', 'M', 1, 836.870),
    ('PND_10', 'M', 1, 860.998),
    ('PND_10', 'M', 1, 767.587),
    ('PND_10', 'M', 1, 818.396),
    ('PND_10', 'M', 1, 875.604),
    ('PND_10', 'M', 2, 851.809),
    ('PND_10', 'M', 2, 876.783),
    ('PND_10', 'M', 2, 891.751),
    ('PND_10', 'M', 2, 819.501),
    ('PND_10', 'M', 2, 792.123),
    ('PND_10', 'M', 2, 922.161),
    ('PND_14', 'F', 1, 507.101),
    ('PND_14', 'F', 1, 580.001),
    ('PND_14', 'F', 1, 565.703),
    ('PND_14', 'F', 1, 490.045),
    ('PND_14', 'F', 1, 512.156),
    ('PND_14', 'F', 1, 576.889),
    ('PND_14', 'F', 2, 670.270),
    ('PND_14', 'F', 2, 731.328),
    ('PND_14', 'F', 2, 702.113),
    ('PND_14', 'F', 2, 609.012),
    ('PND_14', 'F', 2, 689.482),
    ('PND_14', 'F', 2, 736.407),
    ('PND_14', 'M', 1, 789.663),
    ('PND_14', 'M', 1, 886.355),
    ('PND_14', 'M', 1, 838.352),
    ('PND_14', 'M', 1, 838.759),
    ('PND_14', 'M', 1, 830.121),
    ('PND_14', 'M', 1, 879.104),
    ('PND_14', 'M', 2, 653.195),
    ('PND_14', 'M', 2, 695.477),
    ('PND_14', 'M', 2, 757.786),
    ('PND_14', 'M', 2, 692.930),
    ('PND_14', 'M', 2, 789.404),
    ('PND_14', 'M', 2, 782.296),
    ('PNM_18', 'F', 1, 179.129),
    ('PNM_18', 'F', 1, 156.955),
    ('PNM_18', 'F', 1, 155.419),
    ('PNM_18', 'F', 1, 138.414),
    ('PNM_18', 'F', 1, 153.038),
    ('PNM_18', 'F', 1, 195.117),
    ('PNM_18', 'F', 2, 644.894),
    ('PNM_18', 'F', 2, 691.741),
    ('PNM_18', 'F', 2, 678.946),
    ('PNM_18', 'F', 2, 543.781),
    ('PNM_18', 'F', 2, 624.774),
    ('PNM_18', 'F', 2, 700.182),
    ('PNM_18', 'M', 1, 359.809),
    ('PNM_18', 'M', 1, 401.407),
    ('PNM_18', 'M', 1, 358.970),
    ('PNM_18', 'M', 1, 296.313),
    ('PNM_18', 'M', 1, 325.719),
    ('PNM_18', 'M', 1, 403.797),
    ('PNM_18', 'M', 2, 752.933),
    ('PNM_18', 'M', 2, 816.741),
    ('PNM_18', 'M', 2, 866.270),
    ('PNM_18', 'M', 2, 774.435),
    ('PNM_18', 'M', 2, 821.091),
    ('PNM_18', 'M', 2, 822.196),
    ('PND_25', 'F', 1, 580.893),
    ('PND_25', 'F', 1, 647.158),
    ('PND_25', 'F', 1, 641.871),
    ('PND_25', 'F', 1, 589.595),
    ('PND_25', 'F', 1, 623.879),
    ('PND_25', 'F', 1, 652.219),
    ('PND_25', 'F', 2, 792.311),
    ('PND_25', 'F', 2, 844.072),
    ('PND_25', 'F', 2, 798.961),
    ('PND_25', 'F', 2, 806.813),
    ('PND_25', 'F', 2, 824.278),
    ('PND_25', 'F', 2, 868.952),
    ('PND_25', 'M', 1, 391.682),
    ('PND_25', 'M', 1, 458.217),
    ('PND_25', 'M', 1, 436.130),
    ('PND_25', 'M', 1, 384.728),
    ('PND_25', 'M', 1, 425.800),
    ('PND_25', 'M', 1, 436.849),
    ('PND_25', 'M', 2, 742.368),
    ('PND_25', 'M', 2, 805.114),
    ('PND_25', 'M', 2, 796.545),
    ('PND_25', 'M', 2, 711.149),
    ('PND_25', 'M', 2, 748.758),
    ('PND_25', 'M', 2, 794.459),
    ('PNM_02', 'F', 1, 388.310),
    ('PNM_02', 'F', 1, 411.455),
    ('PNM_02', 'F', 1, 430.769),
    ('PNM_02', 'F', 1, 364.887),
    ('PNM_02', 'F', 1, 410.038),
    ('PNM_02', 'F', 1, 441.168),
    ('PNM_02', 'F', 2, 682.991),
    ('PNM_02', 'F', 2, 693.486),
    ('PNM_02', 'F', 2, 697.278),
    ('PNM_02', 'F', 2, 618.103),
    ('PNM_02', 'F', 2, 683.785),
    ('PNM_02', 'F', 2, 696.695),
    ('PNM_02', 'M', 1, 155.815),
    ('PNM_02', 'M', 1, 163.250),
    ('PNM_02', 'M', 1, 183.717),
    ('PNM_02', 'M', 1, 146.031),
    ('PNM_02', 'M', 1, 168.567),
    ('PNM_02', 'M', 1, 192.768),
    ('PNM_02', 'M', 2, 465.991),
    ('PNM_02', 'M', 2, 563.745),
    ('PNM_02', 'M', 2, 531.983),
    ('PNM_02', 'M', 2, 477.801),
    ('PNM_02', 'M', 2, 514.149),
    ('PNM_02', 'M', 2, 543.839),
    ('PND_36', 'F', 1, 600.641),
    ('PND_36', 'F', 1, 666.441),
    ('PND_36', 'F', 1, 618.403),
    ('PND_36', 'F', 1, 544.462),
    ('PND_36', 'F', 1, 569.850),
    ('PND_36', 'F', 1, 538.087),
    ('PND_36', 'F', 2, 147.025),
    ('PND_36', 'F', 2, 136.893),
    ('PND_36', 'F', 2, 150.812),
    ('PND_36', 'F', 2, 154.880),
    ('PND_36', 'F', 2, 166.449),
    ('PND_36', 'F', 2, 191.282),
    ('PND_36', 'M', 1, 426.816),
    ('PND_36', 'M', 1, 471.137),
    ('PND_36', 'M', 1, 465.914),
    ('PND_36', 'M', 1, 418.154),
    ('PND_36', 'M', 1, 447.325),
    ('PND_36', 'M', 1, 451.929),
    ('PND_36', 'M', 2, 262.691),
    ('PND_36', 'M', 2, 240.298),
    ('PND_36', 'M', 2, 228.018),
    ('PND_36', 'M', 2, 216.190),
    ('PND_36', 'M', 2, 256.839),
    ('PND_36', 'M', 2, 245.542),
    ('PND_04', 'F', 1, 452.748),
    ('PND_04', 'F', 1, 493.565),
    ('PND_04', 'F', 1, 513.569),
    ('PND_04', 'F', 1, 385.810),
    ('PND_04', 'F', 1, 462.294),
    ('PND_04', 'F', 1, 511.709),
    ('PND_04', 'F', 2, 675.345),
    ('PND_04', 'F', 2, 833.541),
    ('PND_04', 'F', 2, 732.953),
    ('PND_04', 'F', 2, 655.935),
    ('PND_04', 'F', 2, 767.664),
    ('PND_04', 'F', 2, 845.038),
    ('PND_04', 'M', 1, 286.406),
    ('PND_04', 'M', 1, 282.371),
    ('PND_04', 'M', 1, 279.500),
    ('PND_04', 'M', 1, 277.495),
    ('PND_04', 'M', 1, 272.325),
    ('PND_04', 'M', 1, 333.547),
    ('PND_04', 'M', 2, 324.579),
    ('PND_04', 'M', 2, 239.498),
    ('PND_04', 'M', 2, 294.124),
    ('PND_04', 'M', 2, 290.401),
    ('PND_04', 'M', 2, 259.346),
    ('PND_04', 'M', 2, 338.672),
]

OUT = "/kaggle/working"
PASS_DBIC = -6.0
B = 500
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212606/suppl/GSE212606%5FRAW%2Etar"
TAR = "/tmp/pansci_raw.tar"
SYNAPTIC16 = ['Syn1', 'Snap25', 'Stx1a', 'Syt1', 'Dlg4', 'Homer1', 'Grin1', 'Grin2a',
              'Gria1', 'Gria2', 'Camk2a', 'Bdnf', 'Slc17a7', 'Gad1', 'Gad2', 'Gabra1']
ENC4_X = {"PND_04": 0.133, "PND_10": 0.333, "PND_14": 0.467, "PND_25": 0.833,
          "PND_36": 1.2, "PNM_02": 2.0, "PNM_18": 18.0}
PANSCI_AGES = [3, 6, 12, 16, 23]

def log(*a):
    print(*a, flush=True)

deviations = []

# ------------------------------------------------- ENCODE4 frozen cortex segment (artifact caliber)
enc_df = pd.DataFrame(ENC4_CORTEX_ROWS, columns=["tp", "sex", "rep", "v"])
enc_tp_mean = enc_df.groupby("tp").v.mean()
enc_x6 = np.array([ENC4_X[t] for t in enc_tp_mean.index])[:6]
enc_y6 = enc_tp_mean.values[:6]
log("ENCODE4 cortex frozen means:", dict(zip(enc_tp_mean.index[:6], np.round(enc_y6, 1))))

# ---------------------------------------------------------------- 1. SRA biosample plate->age/genotype mapping
# annotation has NO age/genotype columns (sample = EasySci_<NNN>.<RT_barcode>); the only age source
# is SRA biosample attributes for PRJNA876264 (192 RNA runs). Mapping rule (frozen at execution):
# EasySci_NNN plate index <-> SRA run whose alias/title/attributes contain NNN (or ordered run list).
import re as _re
import xml.etree.ElementTree as _ET

def write_blocker(msg, extra=None):
    log("BLOCKER:", msg)
    row = {"blocker": msg, "cell_annot_cols": None if cell_annot is None else list(cell_annot.columns),
           "gc_probe": gc_probe}
    if extra:
        row.update(extra)
    pd.DataFrame([row]).to_csv(f"{OUT}/pansci_blocker.csv", index=False)
    with open(f"{OUT}/pansci_report.md", "w") as f:
        f.write("# PanSci joint-curve execution report (prereg sections 2-3)\n\nBranch (d): BLOCKER - %s\n\n"
                "Per preregistration, no hard retry; reopen conditions unchanged.\n" % msg)
    sys.exit(0)

def sra_fetch_all():
    os.makedirs("/tmp/geo", exist_ok=True)
    subprocess.run(["curl", "-sS", "--max-time", "600", "-o", "/tmp/geo/sra_uids.json",
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=PRJNA876264&retmax=500&retmode=json"],
                   check=True, timeout=620)
    import json as _json
    uids = _json.load(open("/tmp/geo/sra_uids.json"))["esearchresult"]["idlist"]
    log("sra uids:", len(uids))
    all_xml = []
    for i in range(0, len(uids), 50):
        chunk = ",".join(uids[i:i + 50])
        subprocess.run(["curl", "-sS", "--max-time", "600", "-o", f"/tmp/geo/sra_{i}.xml",
                        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={chunk}&retmode=xml"],
                       check=True, timeout=620)
        all_xml.append(open(f"/tmp/geo/sra_{i}.xml").read())
    return "".join(all_xml)

runs = []
try:
    root = _ET.fromstring(sra_fetch_all())
    for exp in root.iter("EXPERIMENT"):
        alias = exp.get("alias", "") or ""
        title = ""
        for s in exp.iter("SAMPLE"):
            title = s.get("alias", "") or title
            for attr in s.iter("SRAAttribute") or []:
                pass
        attrs = {}
        for attr in root.iter("SRAAttribute"):
            pass  # handled per-sample below
        for elem in exp.iter("SAMPLE_ATTRIBUTES"):
            pass
        runs.append({"alias": alias, "title": title})
    # richer pass: EXPMetadata contains SAMPLE blocks with attributes
    runs = []
    for exp in root.iter("EXPERIMENT"):
        rec = {"alias": exp.get("alias", ""), "title": "", "attrs": {}}
        for s in exp.iter("SAMPLE"):
            rec["title"] = s.get("alias", "") or rec["title"]
        for attr in exp.iter("SRAAttribute"):
            nm = attr.get("name", ""); val = (attr.text or "").strip()
            rec["attrs"][nm] = val
        runs.append(rec)
    log("runs parsed:", len(runs), "| example:", runs[0] if runs else None)
except Exception as e:  # noqa: BLE001
    log("sra fetch failed:", repr(e))
    runs = []

plate_re = _re.compile(r"EasySci[_-]?(\d+)", _re.IGNORECASE)
plate_meta = {}
for r in runs:
    blob = " ".join([str(r.get("alias", "")), str(r.get("title", ""))] +
                    [f"{k}={v}" for k, v in r.get("attrs", {}).items()])
    m = plate_re.search(blob)
    if not m:
        continue
    plate = int(m.group(1))
    low = blob.lower()
    age_m = _re.search(r"(\d+)\s*month", low)
    if not age_m:
        age_m = _re.search(r"age[^a-z]{0,4}(\d+)", low)
    geno = ("5xfad" in low or "apoe" in low or "trem2" in low)
    if plate not in plate_meta:
        plate_meta[plate] = {"age": float(age_m.group(1)) if age_m else np.nan,
                             "ad": geno,
                             "attrs": r.get("attrs", {}),
                             "title": r.get("title", "")}
log("plates mapped:", len(plate_meta), "of 192 expected")
if len(plate_meta) < 30:
    # dump raw runs for audit and take the real prereg branch (d): metadata blocker
    pd.DataFrame(runs).to_csv(f"{OUT}/pansci_sra_runs_dump.csv", index=False)
    write_blocker("SRA biosample attributes do not yield plate->age mapping (dumped raw runs for audit)",
                  {"plates_mapped": len(plate_meta)})

# ------------------------------------------------- tar: annotations only (count matrix handled in section 3)
cell_annot = gene_annot = gc_probe = None
tf = tarfile.open(TAR, "r|*")
for m in tf:
    name = m.name.split("/")[-1]
    fobj = tf.extractfile(m)
    if name.endswith("_RNA_cell_annotation.csv"):
        cell_annot = pd.read_csv(io.TextIOWrapper(fobj, "utf-8"))
        log("cell_annot", cell_annot.shape, list(cell_annot.columns))
    elif name.endswith("_RNA_gene_annotation.csv"):
        gene_annot = pd.read_csv(io.TextIOWrapper(fobj, "utf-8"))
        log("gene_annot", gene_annot.shape, list(gene_annot.columns))
    elif name.endswith("_RNA_gene_count.txt"):
        gc_probe = [next(io.TextIOWrapper(fobj, "utf-8")).strip()]
        log("PROBE:", gc_probe[0])
    else:
        log("skip member", name)
tf.close()

if cell_annot is None or gene_annot is None:
    write_blocker("RNA annotation files missing from tar")

def find_col(df, tokens):
    for c in df.columns:
        lc = str(c).lower()
        if any(tk in lc for tk in tokens):
            return c
    return None

# age/genotype: per-cell plate index from sample field -> plate_meta -> age/WT
sm = cell_annot["sample"].astype(str).str.extract(plate_re)[0]
cell_plate = pd.to_numeric(sm, errors="coerce").values
mapped = cell_annot.assign(_age=[plate_meta.get(int(pl), {}).get("age", np.nan) if pl == pl and int(pl) in plate_meta else np.nan for pl in (cell_plate if cell_plate is not None else [])])
cell_age = mapped["_age"].values
cell_ad = np.array([bool(plate_meta.get(int(pl), {}).get("ad", False)) if pl == pl and int(pl) in plate_meta else False for pl in (cell_plate if cell_plate is not None else [])])
frac_mapped = float(np.isfinite(cell_age).mean())
log("cells with mapped age:", round(frac_mapped, 3))
if frac_mapped < 0.5:
    pd.DataFrame([{"plate": k, **{kk: vv for kk, vv in v.items() if kk != "attrs"}} for k, v in plate_meta.items()]).to_csv(
        f"{OUT}/pansci_plate_meta.csv", index=False)
    write_blocker("plate->age mapping covers <50% of nuclei (see pansci_plate_meta.csv)",
                  {"frac_mapped": frac_mapped})
wt_mask = ~cell_ad
keep = wt_mask & np.isin(cell_age, PANSCI_AGES)
log("WT frac:", round(float(wt_mask.mean()), 3), "| kept cells:", int(keep.sum()), "of", len(cell_annot))
if keep.sum() < 1000:
    write_blocker("WT+age filter leaves <1000 nuclei",
                  {"age_hist": {str(a): int((cell_age == a).sum()) for a in PANSCI_AGES}})
sel_idx = np.where(keep)[0]
sel_age = cell_age[sel_idx]
n_sel = len(sel_idx)
sel_det = pd.to_numeric(cell_annot["Gene_count"], errors="coerce").values[sel_idx]
sel_umi = pd.to_numeric(cell_annot["UMI_count"], errors="coerce").values[sel_idx]
log("det/umi from annotation Gene_count/UMI_count columns")
scan_mode = "mm_target_rows"
log("scan_mode:", scan_mode)

# ------------------------------------------------- 2. target gene row indices (MatrixMarket 1-based row = annotation order + 1)
sym_col = find_col(gene_annot, ["short_name", "short", "symbol"]) or "gene_short_name"
gidx = {}
for i, s in enumerate(gene_annot[sym_col].astype(str)):
    if s in SYNAPTIC16:
        gidx.setdefault(s, i + 1)
log("target gene rows (1-based):", gidx)
if len(gidx) < len(SYNAPTIC16):
    deviations.append("only %d/%d synaptic genes matched in gene annotation" % (len(gidx), len(SYNAPTIC16)))
inv_rows = {v: k for k, v in gidx.items()}

# ------------------------------------------------- 3. MatrixMarket scan: extract target gene rows only
target_vals = {g: ([], []) for g in gidx}
tf = tarfile.open(TAR, "r|*")
for m in tf:
    name = m.name.split("/")[-1]
    if not name.endswith("_RNA_gene_count.txt"):
        continue
    fobj = tf.extractfile(m)
    w = gzip.open(fobj, "rb") if name.endswith(".gz") else fobj
    n_lines = 0
    for raw in io.TextIOWrapper(w, "utf-8"):
        if raw.startswith("%"):
            continue
        n_lines += 1
        if n_lines <= 1:
            hdr = raw.split()
            log("mm header:", hdr)
            continue
        a = raw.split()
        if len(a) < 3:
            continue
        r = int(a[0])
        g = inv_rows.get(r)
        if g is not None:
            c = int(a[1]) - 1
            v = float(a[2])
            cv = target_vals[g]
            cv[0].append(c); cv[1].append(v)
        if n_lines % 20000000 == 0:
            log("mm lines:", n_lines)
    log("mm total nnz rows:", n_lines)
tf.close()
target_vals = {g: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.float64))
               for g, v in target_vals.items() if len(v[0])}
log("targets extracted:", list(target_vals.keys()))
if not target_vals:
    write_blocker("no synaptic gene rows extracted from MatrixMarket matrix")

# ------------------------------------------------- 4. PanSci panel matrix + scoring
M = np.zeros((len(target_vals), n_sel), dtype=np.float64)
glist = list(target_vals.keys())
for j, g in enumerate(glist):
    ci, cv = target_vals[g]
    hit = np.isin(ci, sel_idx)
    ri = np.searchsorted(sel_idx, ci[hit])
    M[j, ri] = cv[hit][: len(ri)]
del target_vals
if scan_mode == "sampled_rows":
    sel_det = det_sample[sel_idx].astype(float)
    sel_umi = np.zeros(n_sel)  # umi unknown in sampled mode -> use det-based lib proxy
    lib = sel_det.copy()
else:
    sel_det = None
    sel_umi = None
lib = sel_det.astype(float) if sel_umi is None else pd.to_numeric(pd.Series(sel_umi), errors="coerce").fillna(0).values
lib[lib <= 0] = 1.0
M_log = np.log1p(M * (10000.0 / lib))
sc_pansci = rank_score(M_log, glist, [], [])
log("PanSci score: mean %.2f median %.2f" % (float(np.nanmean(sc_pansci)), float(np.nanmedian(sc_pansci))))

# ------------------------------------------------- 5. Step 0 gates (prereg section 2)
pan_by_age = pd.DataFrame({"age": sel_age, "s": sc_pansci}).groupby("age").s.mean()
gates = {}
det_med = float(np.median(sel_det))
gates["g1_detection_depth"] = {"pansci_median_ndet": det_med, "threshold": 1500.0,
                               "enc4_reference": "registered range 3-8k; lower quartile nominal 3000; gate = >= half",
                               "pass": bool(det_med >= 1500.0)}
v3 = float(pan_by_age.get(3.0, np.nan))
enc2 = float(enc_y6[5])
seam = abs(v3 - enc2)
gates["g3_seam_jump"] = {"v_enc4_2mo": enc2, "v_pansci_3mo": v3, "seam_abs": seam,
                         "pass": bool(seam <= 3 * max(abs(enc2), abs(v3) if not np.isnan(v3) else 1.0))}
all_pass = gates["g1_detection_depth"]["pass"] and gates["g3_seam_jump"]["pass"] and not np.isnan(v3)
log("STEP0:", json.dumps(gates, default=str))
pd.DataFrame([{"gate": k, "detail": json.dumps(v, default=str)} for k, v in gates.items()]
             ).to_csv(f"{OUT}/scale_compat_pansci.csv", index=False)
pd.DataFrame({"age": sel_age, "score": sc_pansci, "detected_genes": sel_det if sel_det is not None else np.full(n_sel, np.nan)}).to_csv(
    f"{OUT}/pansci_cell_scores.csv", index=False)

# ------------------------------------------------- 6. joint fit (frozen criteria, kernel sign)
def fit_dbic(x, y):
    n = len(x)
    X = np.vstack([np.ones_like(x), x]).T
    p = X @ np.linalg.lstsq(X, y, rcond=None)[0]
    b_lin = n * np.log(max(float(((y - p) ** 2).sum()), 1e-12) / n) + 2 * np.log(n)
    best = (np.inf, None)
    for c in np.unique(x)[1:-1]:
        Xb = np.vstack([np.ones_like(x), np.minimum(x, c)]).T
        p2 = Xb @ np.linalg.lstsq(Xb, y, rcond=None)[0]
        b2 = n * np.log(max(float(((y - p2) ** 2).sum()), 1e-12) / n) + 3 * np.log(n)
        if b2 < best[0]:
            best = (b2, float(c))
    return best[0] - b_lin, best[1]

j_x = np.concatenate([enc_x6, np.array(PANSCI_AGES, dtype=float)])
j_y = np.concatenate([enc_y6, pan_by_age.reindex(PANSCI_AGES).values])
db_full, brk_full = fit_dbic(j_x, j_y)
ok_full = bool(db_full <= PASS_DBIC)
log("joint fit: dbic=%.2f break=%s pass=%s" % (db_full, brk_full, ok_full))

rng = np.random.default_rng(20261213)
enc_tps6 = enc_df[enc_df.tp.isin(enc_tp_mean.index[:6])]
p_by_age_cells = {a: sc_pansci[sel_age == a] for a in PANSCI_AGES}
boot_dbic, boot_brk = [], []
for _ in range(B):
    e_y = enc_tps6.groupby("tp").v.apply(lambda s: float(rng.choice(s.values, len(s), replace=True).mean())).values
    p_y = np.array([float(rng.choice(p_by_age_cells[a], len(p_by_age_cells[a]), replace=True).mean())
                    for a in PANSCI_AGES])
    db, brk = fit_dbic(j_x, np.concatenate([e_y, p_y]))
    boot_dbic.append(db); boot_brk.append(brk)
boot_dbic = np.array(boot_dbic); boot_brk = np.array(boot_brk, dtype=float)
pass_frac = float(np.mean(boot_dbic <= PASS_DBIC))
brk_lo, brk_hi = np.nanpercentile(boot_brk, [2.5, 97.5])
span = float(j_x[-1] - j_x[0])
width_ratio = (brk_hi - brk_lo) / span
touch = bool(brk_hi >= max(j_x[1:-1]) - 1e-9 or brk_lo <= min(j_x[1:-1]) + 1e-9)
inestimable = bool(width_ratio > 0.6 or touch)
deviations.append("ENCODE4-side bootstrap at bundle-row level (28 rows/tp, frozen caliber) instead of preregistered nucleus-level; PanSci side is nucleus-level as preregistered; recorded as deviation")

res = {"dbic_full": db_full, "break_full": brk_full, "plateau_supported": ok_full,
       "bootstrap_pass_frac": pass_frac, "brk_ci_lo": float(brk_lo), "brk_ci_hi": float(brk_hi),
       "ci_width_over_span": float(width_ratio), "touch_edge": touch, "inestimable": inestimable,
       "pansci_by_age": {str(a): float(pan_by_age.get(a, np.nan)) for a in PANSCI_AGES},
       "enc4_frozen_means": {str(t): float(v) for t, v in list(enc_tp_mean.items())[:6]}}
branch = ("a_incompatible" if not all_pass else
          "b_supported_ci_estimable" if ok_full and not inestimable else
          "b_supported_ci_inestimable" if ok_full else
          "c_or_b_not_supported")
log("RESULT branch:", branch)
log("RESULT:", json.dumps(res, default=str))
pd.DataFrame([res]).to_csv(f"{OUT}/pansci_joint_fit.csv", index=False)
with open(f"{OUT}/pansci_report.md", "w") as f:
    f.write("# PanSci brain joint-curve execution report (prereg sections 2-3 verbatim)\n\n"
            "## Branch: **%s**\n\n## Step 0 gates\n\n%s\n\n## Deviations\n\n%s\n\n## Result\n\n%s\n"
            % (branch, json.dumps(gates, default=str), "\n".join("- " + d for d in deviations),
               json.dumps(res, default=str)))
log("DONE")
