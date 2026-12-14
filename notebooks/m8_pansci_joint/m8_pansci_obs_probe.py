# PanSci v13: obs-probe with superblock EOF patch. v12 proved: HEAD valid, stream pipeline works,
# h5py fails only on superblock EOF check (stored_eof=162.5GB vs actual 26.8GB prefix). This version
# patches the superblock EOF-address field to the prefix size so h5py opens the truncated file; obs
# (written by anndata before the big X) should then be readable. Auto-grows the prefix cap if obs
# datasets lie beyond the downloaded region (read errors -> larger cap retry).
import io
import json
import os
import struct
import subprocess
import sys

import numpy as np
import pandas as pd

OUT = "/kaggle/working"
URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247719/suppl/"
       "GSE247719%5F20240213%5FPanSci%5Fall%5Fcells%5Fadata%2Eh5ad%2Egz")
H5 = "/tmp/pansci_head.h5"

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

def stream_prefix(cap):
    if os.path.exists(H5):
        os.remove(H5)
    p1 = subprocess.Popen(["curl", "-sS", "-L", URL], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(["zcat"], stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    total = 0
    with open(H5, "wb") as fout:
        while total < cap:
            chunk = p2.stdout.read(1 << 24)
            if not chunk:
                break
            fout.write(chunk)
            total += len(chunk)
    p1.kill(); p2.kill()
    log("prefix GB:", round(total / 1e9, 2))
    return total

def patch_eof(path, actual):
    """Replace the superblock End-of-File address (stored_eof) with the actual prefix size."""
    with open(path, "r+b") as f:
        head = f.read(2048)
        target = struct.pack("<Q", 162539845755)  # stored_eof reported by h5py in v12
        idx = head.find(target)
        if idx < 0:
            # search any 8-byte value near the header that equals a plausible large EOF
            for off in range(24, 120, 8):
                val = struct.unpack("<Q", head[off:off + 8])[0]
                if val > 1 << 38:
                    idx = off
                    break
        if idx < 0:
            raise RuntimeError("EOF field not found in superblock head")
        f.seek(idx)
        f.write(struct.pack("<Q", actual))
        log("patched EOF at offset", idx)

def read_obs():
    import h5py  # noqa: E402
    f = h5py.File(H5, "r")
    try:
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
                    log("col unreadable (beyond prefix?):", k, repr(e))
                    raise
        idx = None
        if "_index" in obs:
            idx = [c.decode() if isinstance(c, bytes) else str(c) for c in obs["_index"][:]]
        df = pd.DataFrame(recs, index=idx)
        log("obs shape:", df.shape)
        log(df.head(3).to_string())
        return df
    finally:
        f.close()

for cap_gb in [27, 40, 55]:
    total = stream_prefix(cap_gb * 1024**3)
    try:
        patch_eof(H5, total)
    except Exception as e:  # noqa: BLE001
        write_blocker("superblock EOF patch failed", {"err": repr(e)})
    try:
        df = read_obs()
    except Exception as e:  # noqa: BLE001
        log(f"obs not fully inside {cap_gb}GB prefix:", repr(e))
        continue
    df.to_csv(f"{OUT}/pansci_merged_obs.csv")
    with open(f"{OUT}/pansci_report.md", "w") as fh:
        fh.write("# PanSci obs-probe report\n\nobs extracted (prefix cap %dGB): %d rows\n\ncolumns: %s\n"
                 % (cap_gb, df.shape[0], json.dumps(list(df.columns))))
    log("SAVED obs csv; DONE")
    sys.exit(0)

write_blocker("obs not reachable even at 55GB prefix (~34% of file)")
