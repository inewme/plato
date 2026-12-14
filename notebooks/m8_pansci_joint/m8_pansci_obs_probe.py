# PanSci v11: obs-probe (fixed URL: GSE247719_20240213_PanSci_all_cells_adata.h5ad.gz; v10 used a
# wrong filename -> 404 -> 0 bytes). Stream pipeline: curl | zcat | head -c 25G -> truncated h5ad,
# then h5py reads /obs (anndata writes obs before the big X matrix). If obs unreachable -> blocker
# with root-keys diagnostics.
import io
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

OUT = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247719/suppl/"
       "GSE247719%5F20240213%5FPanSci%5Fall%5Fcells%5Fadata%2Eh5ad%2Egz")
H5 = "/tmp/pansci_head.h5"
CAP = 25 * 1024**3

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

hdr = subprocess.run(["curl", "-sSI", URL], capture_output=True, text=True, timeout=300)
log("HEAD:", hdr.stdout[:500], hdr.stderr[:200])
if "404" in hdr.stdout[:50]:
    write_blocker("URL still 404 - filename verification needed", {"head": hdr.stdout[:300]})

log("streaming curl|zcat|head (cap 25GB)...")
p1 = subprocess.Popen(["curl", "-sS", "-L", URL], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
p2 = subprocess.Popen(["zcat"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
with open(H5, "wb") as fout:
    total = 0
    CHUNK = 1 << 24
    while total < CAP:
        chunk = p2.stdout.read(min(CHUNK, CAP - total))
        if not chunk:
            break
        fout.write(chunk)
        total += len(chunk)
        if total % (1 << 30) < CHUNK:
            log("decompressed GB:", round(total / 1e9, 2), flush=True)
p1.kill(); p2.kill()
log("partial h5 GB:", round(os.path.getsize(H5) / 1e9, 2))

import h5py  # noqa: E402

try:
    f = h5py.File(H5, "r")
except Exception as e:  # noqa: BLE001
    write_blocker("h5py cannot open truncated file", {"err": repr(e)})
try:
    log("root keys:", list(f.keys()))
    if "obs" not in f:
        for k in list(f.keys()):
            try:
                log("  ", k, list(f[k].keys())[:8])
            except Exception:  # noqa: BLE001
                pass
        write_blocker("no /obs in reachable prefix (root keys dumped to log)")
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
            except Exception:  # noqa: BLE001
                log("skip unreadable col", k)
    idx = None
    if "_index" in obs:
        idx = [c.decode() if isinstance(c, bytes) else str(c) for c in obs["_index"][:]]
    df = pd.DataFrame(recs, index=idx)
    log("obs shape:", df.shape)
    log("obs head:", df.head(3).to_string())
    df.to_csv(f"{OUT}/pansci_merged_obs.csv")
    with open(f"{OUT}/pansci_report.md", "w") as fh:
        fh.write("# PanSci obs-probe report\n\nobs extracted from truncated merged h5ad: %d rows\n\ncolumns: %s\n"
                 % (df.shape[0], json.dumps(list(df.columns))))
    log("SAVED obs csv; DONE")
finally:
    f.close()
