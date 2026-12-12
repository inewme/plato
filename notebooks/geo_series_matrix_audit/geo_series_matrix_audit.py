# M1 仲裁 v2：修复 characteristics 长度不齐 bug；解析 SuperSeries 家族全部成员
# v1 已定关键事实：GSE132042=SuperSeries(996), GSE132040=Bulk(947, SubSeries of 132042)
# 本版：逐成员解析 method×age×sex×tissue，并定位真正的 FACS subseries
import re, gzip, urllib.request, pandas as pd
from io import StringIO

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{}nnn/{}/matrix/{}_series_matrix.txt.gz"

def fetch_sm(gse):
    prefix = gse[3:6]
    url = BASE.format(prefix, gse, gse)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (plato-m1-audit)"})
    with urllib.request.urlopen(req, timeout=120) as r:
        raw = gzip.decompress(r.read()).decode("utf-8", errors="replace")
    print(f"== {gse}: {len(raw)} chars ==", flush=True)
    fields, meta = {}, []
    for line in raw.splitlines():
        if line.startswith("!Series_") and any(k in line for k in ("title", "summary", "overall_design", "relation")):
            print(line[:200], flush=True)
        if line.startswith("!Sample_"):
            key, _, rest = line.partition("\t")
            vals = [v.replace('"', "") for v in rest.lstrip("\t").split("\t")]
            fields.setdefault(key, []).extend(vals)
    n = max(len(v) for v in fields.values())
    print(f"n_samples = {n}", flush=True)
    return fields, n

def parse_sm(gse):
    fields, n = fetch_sm(gse)
    rows = {k.replace("!Sample_", ""): (v + [""] * (n - len(v))) for k, v in fields.items()}
    df = pd.DataFrame(rows)
    print("columns:", list(df.columns), flush=True)
    print("titles head:", df["title"].head(6).tolist(), flush=True)
    ch = [c for c in df.columns if c.startswith("characteristics")]
    for c in ch:
        vals = df[c].astype(str)
        print(f"{c}: uniq={vals.nunique()} sample: {sorted(set(vals))[:8]}", flush=True)
    recs = []
    for _, row in df.iterrows():
        kv = {}
        for c in ch:
            s = str(row[c])
            if ":" in s:
                k, _, v = s.partition(":")
                kv[k.strip()] = v.strip()
            else:
                kv[f"chx_{c}"] = s
        kv["title"], kv["gsm"] = row["title"], row["geo_accession"]
        recs.append(kv)
    d = pd.DataFrame(recs)
    d.to_csv(f"{gse}_samples_raw.csv", index=False)
    def get_age(t):
        m = re.search(r"(\d+)(?:m|M|month)", str(t))
        return m.group(1) + "m" if m else None
    def get_sex(t):
        m = re.search(r"_([MF])(?:_|$)", str(t))
        return m.group(1) if m else None
    def get_mouse(t):
        m = re.search(r"_(\d+)(?:_\d+)?$", str(t))
        return m.group(1) if m else None
    meth_col = None
    for c in d.columns:
        if c in ("title", "gsm"):
            continue
        if d[c].astype(str).str.contains("facs|droplet|bulk|10x|smart", case=False, regex=True).mean() > 0.4:
            meth_col = c
            break
    print("method col:", meth_col, "| values:", d[meth_col].value_counts().to_dict() if meth_col else None, flush=True)
    d["_method"] = d[meth_col].astype(str) if meth_col else "unknown"
    d["_age"], d["_sex"], d["_mouse"] = d["title"].map(get_age), d["title"].map(get_sex), d["title"].map(get_mouse)
    g = d.groupby(["_method", "_age", "_sex"], dropna=False).agg(
        n_samples=("gsm", "count"), n_mouse_ids=("_mouse", "nunique")).reset_index()
    g.insert(0, "gse", gse)
    print(g.to_string(index=False), flush=True)
    g.to_csv(f"{gse}_summary.csv", index=False)
    return g

outs = []
for gse in ["GSE132042", "GSE132040", "GSE109774", "GSE149590", "GSE193093"]:
    try:
        outs.append(parse_sm(gse))
    except Exception as e:
        print(f"{gse} FAILED: {type(e).__name__}: {e}", flush=True)

ok = [o for o in outs if o is not None]
if ok:
    pd.concat(ok, ignore_index=True).to_csv("all_series_matrix_summary.csv", index=False)
print("DONE", flush=True)
