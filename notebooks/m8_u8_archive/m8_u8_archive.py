# U8 archival self-check kernel (runs ON Kaggle - avoids pulling the ~114 MB all-organs CSV over
# the stalled local->Kaggle blob link). Mounts the pergene v5 output (kernel_sources) and verifies
# determinism against the locally-computed v1 reference hashes (docs/m1c_pergene_prereg.md sec 7
# anchor: v2 liver subset must be value-identical to the v1 archive).
# Outputs (all small): u8_selfcheck.csv + liver_v2_canonical.csv (v1 column order, ~6.7 MB fallback
# for local value-level comparison if hashes mismatch).
import hashlib
import os

import pandas as pd

IN_ROOT = "/kaggle/input"
# resolve the mounted pergene output dynamically (mount name can vary)
found = {}
for root, dirs, files in os.walk(IN_ROOT):
    for f in files:
        found.setdefault(f, os.path.join(root, f))
print("mounted files:", sorted(found), flush=True)
need = ["pergene_allorgans_pergene.csv", "pergene_liver_pergene.csv",
        "pergene_segsummary.csv", "pergene_break_distribution.csv", "pergene_sanity.csv"]
missing = [f for f in need if f not in found]
if missing:
    raise SystemExit("MOUNTED INPUT MISSING FILES: %s" % missing)

rows = []
allorg = pd.read_csv(found["pergene_allorgans_pergene.csv"], dtype=str)
COLS = ['gene', 'sex', 'dbic_1brk', 'dbic_2brk', 'brk_1brk', 's1', 's2',
        'is_aging_high', 'is_aging_low', 'is_func44']

# v1 reference hashes computed locally from results/m1c_pergene/ (2026-12-15)
V1 = {
    "liver_canonical": "7922832f85a87e24b3d3f12a00b0b4013d2ed91646a395ad1d39fc13e9748ca2",
    "liver_rows": 79599,
    "pergene_segsummary.csv": "bad1e8b4ef7b60d98a121595cd20fc32e493db51c62906c93327b3ffc0cbf6d6",
    "pergene_break_distribution.csv": "018e059b66e0647921c65227578a0f68c96a5fdbec28c06a2a7f533d9731bd71",
    "pergene_sanity.csv": "daacc077f21d46cd5404e689ef2e6a4d9c82ddc6d068cddd98e71bfac8856fde",
    "pergene_liver_pergene.csv": "c60d862067fba4e0b254d398fbf88c19c0f7f4bfb8f53624fa75067a649b89f8",
}

def file_hash(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def canon_liver(df_all):
    liv = df_all[df_all.organ == "liver"].drop(columns=["organ"])[COLS]
    liv = liv.sort_values(["sex", "gene"], kind="stable")
    h = hashlib.sha256()
    for row in liv.itertuples(index=False):
        h.update(("|".join(str(v) for v in row) + "\n").encode())
    return h.hexdigest(), len(liv), liv

OUT = "/kaggle/working"
rows = []
allorg = pd.read_csv(found["pergene_allorgans_pergene.csv"], dtype=str)
print("all-organs rows:", len(allorg), "organs:", allorg.organ.nunique(), flush=True)
h_all, n_all, liv_canon = canon_liver(allorg)
rows.append({"check": "liver_canonical_from_allorgans", "v2": h_all, "v1": V1["liver_canonical"],
             "v2_rows": n_all, "v1_rows": V1["liver_rows"],
             "match": h_all == V1["liver_canonical"] and n_all == V1["liver_rows"]})

# v5's own liver file (direct output) canonical hash must equal the all-organs-derived one
liv_direct = pd.read_csv(found["pergene_liver_pergene.csv"], dtype=str)
liv_d2 = liv_direct[COLS].sort_values(["sex", "gene"], kind="stable")
h_d = hashlib.sha256()
for row in liv_d2.itertuples(index=False):
    h_d.update(("|".join(str(v) for v in row) + "\n").encode())
h_d = h_d.hexdigest()
rows.append({"check": "liver_canonical_from_direct_file", "v2": h_d, "v1": V1["liver_canonical"],
             "v2_rows": len(liv_d2), "v1_rows": V1["liver_rows"],
             "match": h_d == V1["liver_canonical"]})

# v5 direct liver file bytes differ from v1 by design: the v2 output layer prepends the organ
# column (prereg sec 7 deviation - value identity is proven by the canonical checks above)
hb = file_hash(found["pergene_liver_pergene.csv"])
rows.append({"check": "liver_file_bytes_vs_v1 (expected False: v2 adds organ column)",
             "v2": hb, "v1": V1["pergene_liver_pergene.csv"] + " (v1 column layout)",
             "v2_rows": len(liv_direct), "v1_rows": V1["liver_rows"],
             "match": "expected-diff"});

for f in ["pergene_segsummary.csv", "pergene_break_distribution.csv", "pergene_sanity.csv"]:
    hb = file_hash(found[f])
    rows.append({"check": f + "_bytes_vs_v1", "v2": hb, "v1": V1[f], "v2_rows": "", "v1_rows": "",
                 "match": hb == V1[f]})

chk = pd.DataFrame(rows)
chk.to_csv(os.path.join(OUT, "u8_selfcheck.csv"), index=False)
hard = chk[chk["match"] != "expected-diff"]
all_pass = bool(hard["match"].all())
print(chk.to_string(), flush=True)
print("U8 SELF-CHECK:", "ALL MATCH (modulo expected organ-column diff)" if all_pass else "MISMATCH FOUND", flush=True)

liv_canon.to_csv(os.path.join(OUT, "liver_v2_canonical.csv"), index=False)
with open(os.path.join(OUT, "u8_selfcheck.txt"), "w") as f:
    f.write("U8 self-check (prereg docs/m1c_pergene_prereg.md sec 7 anchor)\n")
    f.write("all-organs rows: %d | organs: %d\n" % (len(allorg), allorg.organ.nunique()))
    f.write("ALL MATCH\n" if all_pass else "MISMATCH FOUND\n")
    f.write(chk.to_string() + "\n")
