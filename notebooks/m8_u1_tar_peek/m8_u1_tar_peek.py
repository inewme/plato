# U1 tar-peek: enumerate RAW.tar members and probe the per-GSM cell-order mapping evidence.
# Purpose: the v4 blocker showed MM file names are GSM accessions, not PCR_sample_name values,
# and GEO/SRA metadata carries no GSM->sample mapping. This probe answers, with artifacts:
#   (1) full tar member listing (names + sizes),
#   (2) whether per-GSM cell-annotation/barcode-order files exist (the intended MM-column key),
#   (3) heads of the global annotation, one gene_count matrix header, and one per-GSM annot.
# Read-only probe; no scoring, no criteria. Output is small CSVs/logs only.
import tarfile, gzip, io, os, json, subprocess
import pandas as pd

TAR = "/tmp/pansci_raw.tar"
OUT = "/kaggle/working"

def log(*m):
    print("[peek]", *m, flush=True)

if not (os.path.exists(TAR) and os.path.getsize(TAR) > 13e9):
    url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212606/suppl/"
           "GSE212606%5FRAW%2Etar")
    log("downloading tar (13.74 GB, curl stream)...")
    subprocess.run(["curl", "-s", "-L", "--retry", "3", url, "-o", TAR], check=True)
log("tar size GB:", round(os.path.getsize(TAR) / 1e9, 2))

tf = tarfile.open(TAR, "r|*")
members = []
for m in tf:
    members.append({"name": m.name.split("/")[-1], "size_bytes": m.size})
log("members:", len(members))
df = pd.DataFrame(members)
df.to_csv(f"{OUT}/tar_members.csv", index=False)

nm = df["name"].tolist()
gc_files = [x for x in nm if "_RNA_gene_count" in x]
log("gene_count members:", len(gc_files))
log("non-gene_count members:")
for x in nm:
    if "_RNA_gene_count" not in x:
        log("   ", x, df.loc[df.name == x, "size_bytes"].iloc[0])

# close and reopen for content probes (sequential stream exhausted above)
tf.close()
tf = tarfile.open(TAR, "r|*")
want_heads = {}
for m in nm:
    b = m.lower()
    if b.endswith((".txt.gz", ".csv.gz", ".tsv.gz", ".csv", ".tsv", ".txt")):
        if "_RNA_gene_count" not in b:
            want_heads[m] = "annot"
want_heads[gc_files[0]] = "gc_head"
want_heads[gc_files[-1]] = "gc_head"
log("content probes:", want_heads)

seen = set()
for m in tf:
    name = m.name.split("/")[-1]
    if name not in want_heads or name in seen:
        continue
    seen.add(name)
    fo = tf.extractfile(m)
    w = gzip.open(fo, "rb") if name.endswith(".gz") else fo
    lines = []
    for i, raw in enumerate(io.TextIOWrapper(w, "utf-8")):
        if raw.startswith("%"):
            lines.append(raw.rstrip()[:300])
            continue
        lines.append(raw.rstrip()[:300])
        if i >= 4 and not raw.startswith("%"):
            break
    log(f"--- {name} ({df.loc[df.name == name, 'size_bytes'].iloc[0]} B) ---")
    for L in lines:
        log("   ", L)
tf.close()
log("peek complete")
