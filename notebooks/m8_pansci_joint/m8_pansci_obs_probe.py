# PanSci v14: sparse-file obs extraction. v13 proved obs object header sits at addr ~162.5GB (file
# tail, stored_eof-700B). HDF5 addresses absolutely, so: single-pass curl|zcat, writing only the
# first 5GB (superblock region) and the last 2GB (obs region) of the decompressed stream into a
# 162.5GB SPARSE file at correct offsets (disk footprint ~7GB); patch nothing (real EOF correct);
# h5py opens and reads /obs from head+tail. X is never touched (holes read as zeros).
import os
import subprocess
import sys

import json  # noqa: E402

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
    df.to_csv(f"{OUT}/pansci_merged_obs.csv")
    with open(f"{OUT}/pansci_report.md", "w") as fh:
        fh.write("# PanSci obs-probe report\n\nobs extracted via sparse file: %d rows\n\ncolumns: %s\n"
                 % (df.shape[0], json.dumps(list(df.columns))))
    log("SAVED obs csv; DONE")
finally:
    f.close()
