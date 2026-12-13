# PanSci v10: obs-probe route. SI S1A gives animal-level metadata (40 animals, Age(Days), Genotype,
# Gender) but no plate key; the only remaining source of cell/plate->animal mapping is the merged
# h5ad obs (29.8 GB gz). anndata writes obs near the file head (X last), so: HTTP-range download of
# the first ~10 GB of the gzip stream -> stream-decompress ~25 GB -> h5py open truncated file ->
# read /obs -> save obs CSV. If obs not reachable in that prefix -> blocker with diagnostics.
import io
import json
import os
import subprocess

import numpy as np
import pandas as pd

OUT = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247719/suppl/"
       "GSE247719_PanSci_all_cells_adata.h5ad.gz")
PART = "/tmp/pansci_head.gz"
RANGE_GB = 10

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

log("range-downloading first %d GB of gzip stream..." % RANGE_GB)
end_byte = RANGE_GB * 1024**3 - 1
subprocess.run(["curl", "-sS", "-r", f"0-{end_byte}", "-o", PART, URL], check=True, timeout=7200)
log("gz prefix GB:", round(os.path.getsize(PART) / 1e9, 2))

# stream-decompress; HDF5 truncation is tolerated by h5py (objects written before EOF stay readable)
H5 = "/tmp/pansci_head.h5"
log("stream-decompressing to", H5, "(cap 25 GB)...")
with open(PART, "rb") as fin, open(H5, "wb") as fout:
    dec = subprocess.Popen(["zcat"], stdin=fin, stdout=fout, stderr=subprocess.DEVNULL)
    dec.wait()
    log("decompress rc:", dec.returncode)
log("partial h5 GB:", round(os.path.getsize(H5) / 1e9, 2))

import h5py  # noqa: E402
import h5py as h5py_mod  # noqa: F401

ok = True
try:
    f = h5py.File(H5, "r")
except Exception as e:  # noqa: BLE001
    log("h5py open failed:", repr(e))
    ok = False

if ok:
    try:
        log("root keys:", list(f.keys()))
        if "obs" in f:
            obs = f["obs"]
            keys = list(obs.keys())
            log("obs columns:", keys)
            n = f["obs"].get("_index")
            # build obs dataframe from column datasets (each may be categorical-encoded)
            recs = {}
            for k in keys:
                g = obs[k]
                if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
                    cats = [c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]]
                    codes = g["codes"][:]
                    recs[k] = [cats[int(c)] if c >= 0 else None for c in codes]
                else:
                    recs[k] = g[:]
            idx = [c.decode() if isinstance(c, bytes) else c for c in obs["_index"][:]] if "_index" in obs else None
            df = pd.DataFrame(recs, index=idx)
            log("obs shape:", df.shape)
            log("obs head:", df.head(3).to_string())
            df.to_csv(f"{OUT}/pansci_merged_obs.csv")
            log("SAVED obs csv")
            with open(f"{OUT}/pansci_report.md", "w") as fh:
                fh.write("# PanSci obs-probe report\n\nobs extracted from truncated merged h5ad: %d rows, columns: %s\n"
                         % (df.shape[0], json.dumps(list(df.columns))))
            sys.exit(0)
        else:
            log("no /obs in reachable prefix; groups found:", list(f.keys()))
            for k in list(f.keys()):
                try:
                    log("  ", k, list(f[k].keys())[:10])
                except Exception:  # noqa: BLE001
                    pass
    except Exception as e:  # noqa: BLE001
        log("obs read failed:", repr(e))
    f.close()

write_blocker("merged h5ad obs not reachable in first %d GB prefix" % RANGE_GB,
              {"partial_h5_gb": round(os.path.getsize(H5) / 1e9, 2)})
