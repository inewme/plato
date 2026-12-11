# M1 遗留核实第 1 项（v2）：以 figshare 逐组织 h5ad 为权威源，统计动物数与 QC-2 分布
# v1 教训：S3 full-metadata.csv 为不完整版本（FACS 仅 3/18/21/24 月，缺 6-15/27m），不可作依据
import subprocess, re, json, urllib.request, pandas as pd

ART = "https://api.figshare.com/v2/articles/12654728"
with urllib.request.urlopen(ART, timeout=60) as r:
    files = json.load(r)["files"]
print("item files:")
for f in files:
    print(" ", f["name"], f["size"])

# 目标组织：肝（M2 门槛）+ axis2 已建轴的组织（心/肌/脑）
PATTERNS = ["liver", "heart", "limb_muscle", "brain", "marrow"]
sel = [f for f in files if any(re.search(p, f["name"], re.I) for p in PATTERNS)
       and f["name"].endswith(".h5ad")]
print("selected:", [f["name"] for f in sel])

def counts_from_h5ad(path, name):
    import h5py, numpy as np
    with h5py.File(path, "r") as h5:
        obs = h5["obs"]
        def col(field):
            g = obs[field]
            ids = g["categories"][:]
            codes = g["codes"][:]
            arr = ids[codes] if codes.dtype.kind in "i8i4i2" else codes
            return [c.decode() if isinstance(c, bytes) else str(c) for c in arr]
        cols = list(obs.keys())
        out = {"file": name, "n_obs": len(obs["index"][:]), "obs_cols": cols}
        need = {}
        for key, cands in [("method", ["method"]), ("age", ["age"]), ("sex", ["sex"]),
                           ("mouse", ["mouse.id", "mouse_id", "mouse"]),
                           ("ct", ["cell_ontology_class"]), ("tissue", ["tissue", "subtissue"])]:
            for c in cands:
                if c in cols:
                    need[key] = col(c)
                    break
        df = pd.DataFrame(need)
        # 动物数：method × (tissue/subtissue) × age × sex
        dims = ["method"] + ([c for c in ["tissue"] if c in df.columns]) + ["age", "sex"]
        g = (df.groupby(dims)["mouse"].nunique().reset_index(name="n_animals"))
        g.insert(0, "file", name)
        # FACS QC-2：动物 × cell type 细胞数
        qc = None
        if "ct" in df.columns:
            facs = df[df["method"].astype(str).str.contains("facs", case=False, na=False)]
            if len(facs):
                cnt = facs.groupby(["age", "mouse", "ct"]).size().reset_index(name="n_cells")
                qc = dict(n_groups=len(cnt), share_lt100=round((cnt.n_cells < 100).mean(), 4),
                          median=cnt.n_cells.median(), p90=int(cnt.n_cells.quantile(0.9)),
                          max=int(cnt.n_cells.max()))
        return g, qc, df

rows, qcs = [], []
for f in sel:
    dst = "/tmp/" + f["name"]
    print("downloading", f["name"], f["size"], "bytes ...", flush=True)
    subprocess.run(["wget", "-q", "-O", dst, f["download_url"]], check=True)
    g, qc, df = counts_from_h5ad(dst, f["name"])
    rows.append(g)
    print(g.to_string(index=False))
    if qc:
        print("FACS QC-2:", qc)
    qcs.append({"file": f["name"], **(qc or {})})
    # 落盘每文件明细（动物数表 + facs 伪样本计数）
    g.to_csv(f"animals_{f['name'].replace('.h5ad','')}.csv", index=False)
    if "ct" in df.columns:
        facs = df[df["method"].astype(str).str.contains("facs", case=False, na=False)]
        if len(facs):
            facs.groupby(["age", "mouse", "ct"]).size().reset_index(name="n_cells") \
                .to_csv(f"facs_cellcounts_{f['name'].replace('.h5ad','')}.csv", index=False)

pd.concat(rows, ignore_index=True).to_csv("all_animals_by_age_sex.csv", index=False)
pd.DataFrame(qcs).to_csv("facs_qc2_summary.csv", index=False)
print("DONE")
