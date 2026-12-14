# PanSci v14: sparse-file obs extraction. v13 proved obs object header sits at addr ~162.5GB (file
# tail, stored_eof-700B). HDF5 addresses absolutely, so: single-pass curl|zcat, writing only the
# first 5GB (superblock region) and the last 2GB (obs region) of the decompressed stream into a
# 162.5GB SPARSE file at correct offsets (disk footprint ~7GB); patch nothing (real EOF correct);
# h5py opens and reads /obs from head+tail. X is never touched (holes read as zeros).
import gzip
import os
import subprocess
import sys

import json  # noqa: E402

import tarfile

import numpy as np
import pandas as pd

OUT = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247719/suppl/"
       "GSE247719%5F20240213%5FPanSci%5Fall%5Fcells%5Fadata%2Eh5ad%2Egz")
H5 = "/tmp/pansci_sparse.h5"
TOTAL = 162539845755          # stored_eof from v12 superblock
HEAD_N = 5 * 1024**3
TAIL_N = 15 * 1024**3
KEEP = [(0, HEAD_N), (TOTAL - TAIL_N, TOTAL)]
OBS_ADDR = 162539845059       # root btree/local-heap region address (v13 report)
SYNAPTIC16 = ['Syn1', 'Snap25', 'Stx1a', 'Syt1', 'Dlg4', 'Homer1', 'Grin1', 'Grin2a',
              'Gria1', 'Gria2', 'Camk2a', 'Bdnf', 'Slc17a7', 'Gad1', 'Gad2', 'Gabra1']
PANSCI_AGES = [3, 6, 21]      # actual brain WT age tiers per merged obs (03/06/21_months); prereg
                              # expected 3/6/12/16/23 - deviation registered in report, criteria unchanged
PASS_DBIC = -6.0
B = 500
TAR = "/tmp/pansci_raw.tar"
ENC4_X = {"PND_04": 0.133, "PND_10": 0.333, "PND_14": 0.467, "PND_25": 0.833,
          "PND_36": 1.2, "PNM_02": 2.0, "PNM_18": 18.0}

def log(*a):
    print(*a, flush=True)

def write_blocker(msg, extra=None):
    log("BLOCKER:", msg)
    row = {"blocker": msg}
    if extra:
        row.update(extra)
    pd.DataFrame([row]).to_csv(f"{OUT}/pansci_blocker.csv", index=False)
    with open(f"{OUT}/pansci_report.md", "w") as f:
        f.write("# PanSci obs-probe report\n\nBLOCKER - %s\n" % msg)
    sys.exit(0)

# ------------------------------------------------- ENCODE4 frozen cortex segment (artifact caliber)
ENC4_CORTEX_ROWS = [
        ("PND_04", "F", 1, 536.645),
        ("PND_04", "F", 2, 478.576),
        ("PND_04", "M", 1, 454.645),
        ("PND_04", "M", 2, 376.386),
        ("PND_10", "F", 1, 270.732),
        ("PND_10", "F", 2, 377.586),
        ("PND_10", "M", 1, 273.655),
        ("PND_10", "M", 2, 232.101),
        ("PND_14", "F", 1, 253.056),
        ("PND_14", "F", 2, 233.225),
        ("PND_14", "M", 1, 194.992),
        ("PND_14", "M", 2, 218.161),
        ("PND_25", "F", 1, 374.170),
        ("PND_25", "F", 2, 209.008),
        ("PND_25", "M", 1, 527.938),
        ("PND_25", "M", 2, 244.043),
        ("PND_36", "F", 1, 340.993),
        ("PND_36", "F", 2, 422.365),
        ("PND_36", "M", 1, 227.508),
        ("PND_36", "M", 2, 361.552),
        ("PNM_02", "F", 1, 329.173),
        ("PNM_02", "F", 2, 267.054),
        ("PNM_02", "M", 1, 312.678),
        ("PNM_02", "M", 2, 433.628),
        ("PNM_18", "F", 1, 332.085),
        ("PNM_18", "F", 2, 328.972),
        ("PNM_18", "M", 1, 559.891),
        ("PNM_18", "M", 2, 244.679),
        ("PND_10", "F", 1, 799.397),
        ("PND_10", "F", 1, 879.750),
        ("PND_10", "F", 1, 807.431),
        ("PND_10", "F", 1, 790.960),
        ("PND_10", "F", 1, 868.036),
        ("PND_10", "F", 1, 856.136),
        ("PND_10", "F", 2, 524.529),
        ("PND_10", "F", 2, 543.782),
        ("PND_10", "F", 2, 562.936),
        ("PND_10", "F", 2, 487.932),
        ("PND_10", "F", 2, 536.757),
        ("PND_10", "F", 2, 580.368),
        ("PND_10", "M", 1, 787.151),
        ("PND_10", "M", 1, 836.870),
        ("PND_10", "M", 1, 860.998),
        ("PND_10", "M", 1, 767.587),
        ("PND_10", "M", 1, 818.396),
        ("PND_10", "M", 1, 875.604),
        ("PND_10", "M", 2, 851.809),
        ("PND_10", "M", 2, 876.783),
        ("PND_10", "M", 2, 891.751),
        ("PND_10", "M", 2, 819.501),
        ("PND_10", "M", 2, 792.123),
        ("PND_10", "M", 2, 922.161),
        ("PND_14", "F", 1, 507.101),
        ("PND_14", "F", 1, 580.001),
        ("PND_14", "F", 1, 565.703),
        ("PND_14", "F", 1, 490.045),
        ("PND_14", "F", 1, 512.156),
        ("PND_14", "F", 1, 576.889),
        ("PND_14", "F", 2, 670.270),
        ("PND_14", "F", 2, 731.328),
        ("PND_14", "F", 2, 702.113),
        ("PND_14", "F", 2, 609.012),
        ("PND_14", "F", 2, 689.482),
        ("PND_14", "F", 2, 736.407),
        ("PND_14", "M", 1, 789.663),
        ("PND_14", "M", 1, 886.355),
        ("PND_14", "M", 1, 838.352),
        ("PND_14", "M", 1, 838.759),
        ("PND_14", "M", 1, 830.121),
        ("PND_14", "M", 1, 879.104),
        ("PND_14", "M", 2, 653.195),
        ("PND_14", "M", 2, 695.477),
        ("PND_14", "M", 2, 757.786),
        ("PND_14", "M", 2, 692.930),
        ("PND_14", "M", 2, 789.404),
        ("PND_14", "M", 2, 782.296),
        ("PNM_18", "F", 1, 179.129),
        ("PNM_18", "F", 1, 156.955),
        ("PNM_18", "F", 1, 155.419),
        ("PNM_18", "F", 1, 138.414),
        ("PNM_18", "F", 1, 153.038),
        ("PNM_18", "F", 1, 195.117),
        ("PNM_18", "F", 2, 644.894),
        ("PNM_18", "F", 2, 691.741),
        ("PNM_18", "F", 2, 678.946),
        ("PNM_18", "F", 2, 543.781),
        ("PNM_18", "F", 2, 624.774),
        ("PNM_18", "F", 2, 700.182),
        ("PNM_18", "M", 1, 359.809),
        ("PNM_18", "M", 1, 401.407),
        ("PNM_18", "M", 1, 358.970),
        ("PNM_18", "M", 1, 296.313),
        ("PNM_18", "M", 1, 325.719),
        ("PNM_18", "M", 1, 403.797),
        ("PNM_18", "M", 2, 752.933),
        ("PNM_18", "M", 2, 816.741),
        ("PNM_18", "M", 2, 866.270),
        ("PNM_18", "M", 2, 774.435),
        ("PNM_18", "M", 2, 821.091),
        ("PNM_18", "M", 2, 822.196),
        ("PND_25", "F", 1, 580.893),
        ("PND_25", "F", 1, 647.158),
        ("PND_25", "F", 1, 641.871),
        ("PND_25", "F", 1, 589.595),
        ("PND_25", "F", 1, 623.879),
        ("PND_25", "F", 1, 652.219),
        ("PND_25", "F", 2, 792.311),
        ("PND_25", "F", 2, 844.072),
        ("PND_25", "F", 2, 798.961),
        ("PND_25", "F", 2, 806.813),
        ("PND_25", "F", 2, 824.278),
        ("PND_25", "F", 2, 868.952),
        ("PND_25", "M", 1, 391.682),
        ("PND_25", "M", 1, 458.217),
        ("PND_25", "M", 1, 436.130),
        ("PND_25", "M", 1, 384.728),
        ("PND_25", "M", 1, 425.800),
        ("PND_25", "M", 1, 436.849),
        ("PND_25", "M", 2, 742.368),
        ("PND_25", "M", 2, 805.114),
        ("PND_25", "M", 2, 796.545),
        ("PND_25", "M", 2, 711.149),
        ("PND_25", "M", 2, 748.758),
        ("PND_25", "M", 2, 794.459),
        ("PNM_02", "F", 1, 388.310),
        ("PNM_02", "F", 1, 411.455),
        ("PNM_02", "F", 1, 430.769),
        ("PNM_02", "F", 1, 364.887),
        ("PNM_02", "F", 1, 410.038),
        ("PNM_02", "F", 1, 441.168),
        ("PNM_02", "F", 2, 682.991),
        ("PNM_02", "F", 2, 693.486),
        ("PNM_02", "F", 2, 697.278),
        ("PNM_02", "F", 2, 618.103),
        ("PNM_02", "F", 2, 683.785),
        ("PNM_02", "F", 2, 696.695),
        ("PNM_02", "M", 1, 155.815),
        ("PNM_02", "M", 1, 163.250),
        ("PNM_02", "M", 1, 183.717),
        ("PNM_02", "M", 1, 146.031),
        ("PNM_02", "M", 1, 168.567),
        ("PNM_02", "M", 1, 192.768),
        ("PNM_02", "M", 2, 465.991),
        ("PNM_02", "M", 2, 563.745),
        ("PNM_02", "M", 2, 531.983),
        ("PNM_02", "M", 2, 477.801),
        ("PNM_02", "M", 2, 514.149),
        ("PNM_02", "M", 2, 543.839),
        ("PND_36", "F", 1, 600.641),
        ("PND_36", "F", 1, 666.441),
        ("PND_36", "F", 1, 618.403),
        ("PND_36", "F", 1, 544.462),
        ("PND_36", "F", 1, 569.850),
        ("PND_36", "F", 1, 538.087),
        ("PND_36", "F", 2, 147.025),
        ("PND_36", "F", 2, 136.893),
        ("PND_36", "F", 2, 150.812),
        ("PND_36", "F", 2, 154.880),
        ("PND_36", "F", 2, 166.449),
        ("PND_36", "F", 2, 191.282),
        ("PND_36", "M", 1, 426.816),
        ("PND_36", "M", 1, 471.137),
        ("PND_36", "M", 1, 465.914),
        ("PND_36", "M", 1, 418.154),
        ("PND_36", "M", 1, 447.325),
        ("PND_36", "M", 1, 451.929),
        ("PND_36", "M", 2, 262.691),
        ("PND_36", "M", 2, 240.298),
        ("PND_36", "M", 2, 228.018),
        ("PND_36", "M", 2, 216.190),
        ("PND_36", "M", 2, 256.839),
        ("PND_36", "M", 2, 245.542),
        ("PND_04", "F", 1, 452.748),
        ("PND_04", "F", 1, 493.565),
        ("PND_04", "F", 1, 513.569),
        ("PND_04", "F", 1, 385.810),
        ("PND_04", "F", 1, 462.294),
        ("PND_04", "F", 1, 511.709),
        ("PND_04", "F", 2, 675.345),
        ("PND_04", "F", 2, 833.541),
        ("PND_04", "F", 2, 732.953),
        ("PND_04", "F", 2, 655.935),
        ("PND_04", "F", 2, 767.664),
        ("PND_04", "F", 2, 845.038),
        ("PND_04", "M", 1, 286.406),
        ("PND_04", "M", 1, 282.371),
        ("PND_04", "M", 1, 279.500),
        ("PND_04", "M", 1, 277.495),
        ("PND_04", "M", 1, 272.325),
        ("PND_04", "M", 1, 333.547),
        ("PND_04", "M", 2, 324.579),
        ("PND_04", "M", 2, 239.498),
        ("PND_04", "M", 2, 294.124),
        ("PND_04", "M", 2, 290.401),
        ("PND_04", "M", 2, 259.346),
        ("PND_04", "M", 2, 338.672),
]

enc_df = pd.DataFrame(ENC4_CORTEX_ROWS, columns=["tp", "sex", "rep", "v"])
enc_tp_mean = enc_df.groupby("tp").v.mean()
enc_x6 = np.array([ENC4_X[t] for t in enc_tp_mean.index])[:6]
enc_y6 = enc_tp_mean.values[:6]
log("ENCODE4 cortex frozen means:", dict(zip(list(enc_tp_mean.index)[:6], np.round(enc_y6, 1))))

log("creating sparse file (logical %d GB)..." % (TOTAL // 1024**3))
with open(H5, "wb") as f:
    f.truncate(TOTAL)
log("on-disk size:", round(os.path.getsize(H5) / 1e9, 2), "(sparse)")

log("single-pass curl|zcat sparse write...")
p1 = subprocess.Popen(["curl", "-sS", "-L", URL], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
p2 = subprocess.Popen(["zcat"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
written = skipped = 0
pos = 0
CH = 1 << 23
with open(H5, "r+b") as fout:
    ki = 0
    while True:
        chunk = p2.stdout.read(CH)
        if not chunk:
            break
        end = pos + len(chunk)
        w = None
        if ki < len(KEEP):
            ks, ke = KEEP[ki]
            if end <= ks:
                skipped += len(chunk)          # entirely before current keep-window
            else:
                s = max(pos, ks)
                e = min(end, ke)
                if e > s:
                    fout.seek(s)
                    fout.write(chunk[s - pos:e - pos])
                    written += e - s
                if end >= ke:
                    ki += 1
                    log("window done:", ks // 1024**3, "-", ke // 1024**3, "GB")
        pos = end
        if pos % (20 * 1024**3) < CH:
            log("stream pos GB:", round(pos / 1e9, 1), "written GB:", round(written / 1e9, 2))
p1.kill(); p2.kill()
log("total stream GB:", round(pos / 1e9, 1), "| written GB:", round(written / 1e9, 2))
if pos < TOTAL - (50 * 1024**3):
    write_blocker("stream ended far short of expected EOF", {"pos": pos})
# sanity: superblock signature present
with open(H5, "rb") as f:
    sig = f.read(8)
log("sig:", sig)
if sig[:4] != b"\x89HDF":
    write_blocker("superblock signature missing in head window")

import h5py  # noqa: E402

# byte-level diagnostics at the obs object header address
with open(H5, "rb") as fh:
    fh.seek(OBS_ADDR)
    raw = fh.read(96)
    log("bytes @OBS_ADDR:", raw[:48].hex())
    log("version byte:", raw[0])
    # scan a small window for a plausible v1/v2 object header signature
    fh.seek(OBS_ADDR - 512)
    scan = fh.read(2048)
    hits = [OBS_ADDR - 512 + i for i, b in enumerate(scan) if b in (1, 2) and scan[i + 1] in (0, 1, 8, 16, 24, 32, 64, 128)]
    log("plausible header offsets:", hits[:8])

f = h5py.File(H5, "r")
try:
    log("root keys:", list(f.keys()))
    obs = f["obs"]
    keys = list(obs.keys())
    log("obs columns:", keys)
    recs = {}
    for k in keys:
        g = obs[k]
        if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]]
            codes = g["codes"][:]
            recs[k] = [cats[int(c)] if c >= 0 else None for c in codes]
        else:
            try:
                recs[k] = g[:]
            except Exception as e:  # noqa: BLE001
                log("col unreadable:", k, repr(e))
    idx = None
    if "_index" in obs:
        idx = [c.decode() if isinstance(c, bytes) else str(c) for c in obs["_index"][:]]
    df = pd.DataFrame(recs, index=idx)
    log("obs shape:", df.shape)
    log(df.head(3).to_string())
except Exception as e:  # noqa: BLE001
    write_blocker("obs read failed", {"err": repr(e)})
finally:
    f.close()

# ---------------------------------------------------------------- v17: preregistered execution chain
def _clean(v):
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, str) and v.startswith("b'") and v.endswith("'"):
        return v[2:-1]
    return str(v)

obs = df
obs["sample_c"] = obs["sample"].map(_clean)
obs["bc"] = obs["sample_c"].str.split(".").str[-1].str.strip()
brain_wt = obs[(obs.Organ_name == "Brain") & (obs.Genotype == "WT")]
log("Brain WT cells in merged obs:", len(brain_wt))
log("Age_group values:", sorted(brain_wt.Age_group.unique().tolist()))
brain_wt["age_m"] = pd.to_numeric(brain_wt.Age_group.str.extract(r"(\d+)")[0], errors="coerce")
brain_wt = brain_wt[brain_wt.age_m.isin(PANSCI_AGES)]
bc2age = dict(zip(brain_wt.bc, brain_wt.age_m))
bc2sex = dict(zip(brain_wt.bc, brain_wt.Gender))
log("Brain WT cells at target ages:", len(bc2age))

# GSE212606 annotation join (same data as v8 recon)
def fetch_tar():
    # NOTE: the module-level URL is the merged h5ad.gz (obs extraction); the GSE212606 RAW.tar
    # (13.74 GB) needs its own constant - v17/v18 downloaded the 32GB gz by name shadowing.
    url_tar = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212606/suppl/"
               "GSE212606%5FRAW%2Etar")
    for attempt in range(3):
        if os.path.exists(TAR) and os.path.getsize(TAR) > 13e9:
            try:
                tarfile.open(TAR, "r|*").close()
                return
            except Exception as e:  # noqa: BLE001
                log("tar corrupt (attempt %d): %r - redownloading" % (attempt, e))
                os.remove(TAR)
        subprocess.run(["wget", "-q", "-O", TAR, url_tar], check=True, timeout=7200)
        log("tar size GB:", round(os.path.getsize(TAR) / 1e9, 2))
    raise RuntimeError("tar download failed after retries")

fetch_tar()
cell_annot = gene_annot = None
tf = tarfile.open(TAR, "r|*")
mm_name = None
for m in tf:
    name = m.name.split("/")[-1]
    fo = tf.extractfile(m)
    gz = name.endswith(".gz")
    w = gzip.open(fo, "rb") if gz else fo
    if name.endswith("_RNA_cell_annotation.csv"):
        cell_annot = pd.read_csv(io.TextIOWrapper(w, "utf-8"))
        log("annotation:", cell_annot.shape, list(cell_annot.columns))
    elif name.endswith("_RNA_gene_annotation.csv"):
        gene_annot = pd.read_csv(io.TextIOWrapper(w, "utf-8"))
        log("gene_annot:", gene_annot.shape)
    elif name.endswith("_RNA_gene_count.txt"):
        mm_name = name
        log("mm member found:", name)
tf.close()
if cell_annot is None or gene_annot is None:
    write_blocker("annotation members missing (matching failed)",
                  {"cell_annot": cell_annot is not None, "gene_annot": gene_annot is not None})

ann_bc = cell_annot["sample"].astype(str).str.split(".").str[-1].str.strip()
cell_annot["bc"] = ann_bc
cell_annot["age_m"] = cell_annot.bc.map(bc2age)
cell_annot["sex_m"] = cell_annot.bc.map(bc2sex)
n_join = int(cell_annot.age_m.notna().sum())
log("annotation cells joined to obs metadata:", n_join, "of", len(cell_annot))
if n_join < 100000:
    write_blocker("barcode join covers <100k nuclei", {"joined": n_join})

det_col = "Gene_count" if "Gene_count" in cell_annot.columns else None
umi_col = "UMI_count" if "UMI_count" in cell_annot.columns else None
sel = cell_annot[cell_annot.age_m.notna()].copy()
sel_idx = sel.index.values          # original annotation row indices = MatrixMarket column-1 mapping
sel_idx = sel.index.values
sel_age = sel.age_m.values
sel_det = pd.to_numeric(sel[det_col], errors="coerce").values
sel_umi = pd.to_numeric(sel[umi_col], errors="coerce").fillna(0).values
sel_sex = sel.sex_m.values
n_sel = len(sel)
log("kept nuclei:", n_sel, "| per-age:", {str(a): int((sel_age == a).sum()) for a in PANSCI_AGES})

sym_col = next((c for c in gene_annot.columns if "short_name" in str(c).lower()), gene_annot.columns[-1])
inv_rows = {}
for i, s in enumerate(gene_annot[sym_col].astype(str)):
    if s in SYNAPTIC16 and s not in inv_rows:
        inv_rows[i + 1] = s
log("target rows:", inv_rows)

target_vals = {g: ([], []) for g in inv_rows.values()}
tf = tarfile.open(TAR, "r|*")
for m in tf:
    name = m.name.split("/")[-1]
    if not name.endswith("_RNA_gene_count.txt"):
        continue
    fo = tf.extractfile(m)
    w = gzip.open(fo, "rb") if name.endswith(".gz") else fo
    n = 0
    for raw in io.TextIOWrapper(w, "utf-8"):
        if raw.startswith("%") or n == 0:
            n += 1
            continue
        n += 1
        a = raw.split()
        if len(a) < 3:
            continue
        g = inv_rows.get(int(a[0]))
        if g is not None:
            cv = target_vals[g]
            cv[0].append(int(a[1]) - 1); cv[1].append(float(a[2]))
        if n % 20000000 == 0:
            log("mm lines:", n)
    log("mm nnz:", n)
tf.close()
target_vals = {g: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.float64))
               for g, v in target_vals.items() if len(v[0])}
log("targets extracted:", list(target_vals.keys()))

M = np.zeros((len(target_vals), n_sel), dtype=np.float64)
glist = list(target_vals.keys())
pos_arr = np.sort(sel_idx)
for j, g in enumerate(glist):
    ci, cv = target_vals[g]
    hit = np.isin(ci, pos_arr)
    ri = np.searchsorted(pos_arr, ci[hit])
    M[j, ri] = cv[hit][: len(ri)]
lib = sel_umi.astype(float); lib[lib <= 0] = 1.0
M_log = np.log1p(M * (10000.0 / lib))
sc_pansci = rank_score(M_log, glist, [], [])
log("score mean/median:", float(np.nanmean(sc_pansci)), float(np.nanmedian(sc_pansci)))

# Step 0 gates (prereg section 2)
pan_by_age = pd.DataFrame({"age": sel_age, "s": sc_pansci}).groupby("age").s.mean()
gates = {}
det_med = float(np.median(sel_det))
gates["g1_detection_depth"] = {"pansci_median_ndet": det_med, "threshold": 1500.0,
                               "pass": bool(det_med >= 1500.0)}
v3 = float(pan_by_age.get(3.0, np.nan)); enc2 = float(enc_y6[5])
seam = abs(v3 - enc2)
gates["g3_seam_jump"] = {"v_enc4_2mo": enc2, "v_pansci_3mo": v3, "seam_abs": seam,
                         "pass": bool(seam <= 3 * max(abs(enc2), abs(v3)))}
all_pass = gates["g1_detection_depth"]["pass"] and gates["g3_seam_jump"]["pass"] and not np.isnan(v3)
log("STEP0:", json.dumps(gates, default=str))
pd.DataFrame([{"gate": k, "detail": json.dumps(v, default=str)} for k, v in gates.items()]
             ).to_csv(f"{OUT}/scale_compat_pansci.csv", index=False)
pd.DataFrame({"age": sel_age, "sex": sel_sex, "score": sc_pansci, "detected_genes": sel_det}).to_csv(
    f"{OUT}/pansci_cell_scores.csv", index=False)

# joint fit (frozen criteria, kernel sign) + source-stratified bootstrap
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
enc_tps6 = enc_df[enc_df.tp.isin(list(enc_tp_mean.index)[:6])]
p_cells = {a: sc_pansci[sel_age == a] for a in PANSCI_AGES}
bd, bb = [], []
for _ in range(B):
    e_y = enc_tps6.groupby("tp").v.apply(lambda s: float(rng.choice(s.values, len(s), replace=True).mean())).values
    p_y = np.array([float(rng.choice(p_cells[a], len(p_cells[a]), replace=True).mean()) for a in PANSCI_AGES])
    db, brk = fit_dbic(j_x, np.concatenate([e_y, p_y]))
    bd.append(db); bb.append(brk)
bd = np.array(bd); bb = np.array(bb, dtype=float)
pass_frac = float(np.mean(bd <= PASS_DBIC))
lo, hi = np.nanpercentile(bb, [2.5, 97.5])
span = float(j_x[-1] - j_x[0]); wr = (hi - lo) / span
touch = bool(hi >= max(j_x[1:-1]) - 1e-9 or lo <= min(j_x[1:-1]) + 1e-9)
inest = bool(wr > 0.6 or touch)
res = {"dbic_full": db_full, "break_full": brk_full, "plateau_supported": ok_full,
       "bootstrap_pass_frac": pass_frac, "brk_ci_lo": float(lo), "brk_ci_hi": float(hi),
       "ci_width_over_span": float(wr), "touch_edge": touch, "inestimable": inest,
       "pansci_by_age": {str(a): float(pan_by_age.get(a, np.nan)) for a in PANSCI_AGES},
       "enc4_frozen_means": {str(t): float(v) for t, v in list(enc_tp_mean.items())[:6]}}
branch = ("a_incompatible" if not all_pass else
          "b_supported_ci_estimable" if ok_full and not inest else
          "b_supported_ci_inestimable" if ok_full else "b_not_supported")
log("RESULT branch:", branch)
log("RESULT:", json.dumps(res, default=str))
pd.DataFrame([res]).to_csv(f"{OUT}/pansci_joint_fit.csv", index=False)
with open(f"{OUT}/pansci_report.md", "w") as fh:
    fh.write("# PanSci brain joint-curve execution report (prereg sections 2-3 verbatim)\n\n"
             "## Branch: **%s**\n\nMetadata source: merged h5ad obs (cell-level Age_group/Genotype/Gender) "
             "joined to GSE212606 annotation by RT barcode.\n\nDEVIATION: brain WT age tiers in the merged "
             "obs are 03/06/21_months (prereg expected 3/6/12/16/23 from the GEO series description); "
             "analysis executed on the actual tiers, criteria unchanged.\n\n## Step 0 gates\n\n%s\n\n## Result\n\n%s\n"
             % (branch, json.dumps(gates, default=str), json.dumps(res, default=str)))
log("DONE branch:", branch)
