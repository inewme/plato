# M3 描述性模块：TMS droplet 肝逐细胞类型 func 轨迹（描述性，不加判定负担）
#
# 依据：用户最终口径 2026-12-12 第 3 条——肝细胞池化 func 1→21m 平坦（4383–4956）而 bulk func 大降，
# 升格为正式发现（bulk 肝功能衰退主要来自细胞组成漂移）；M3 报告顺带产出逐细胞类型 func 轨迹描述性模块。
# 预注册 §1 冻结"M3 不做 func 标志跑批"（bulk 层）——本模块为单细胞层描述性补充，不进推断、无判据、无 Go/No-Go。
#
# 数据通路：任务 1 试点（notebooks/m2_func_scrna_pilot）同款——figshare 官方 processed 肝 h5ad
# + S3 full-metadata.csv 权威标签 join（droplet 侧 cell 列精确匹配）。
# 池化：每动物每细胞类型 sum 原始计数 → norm_log(CP10K+log1p) → rank_score（plato_assets 同口径）。
# 纳入口径（描述性记录，非判定）：每动物每细胞类型 ≥100 细胞计入主表；<100 记录但不计入年龄均值。
import importlib.util
import os
import subprocess
import sys

import numpy as np
import pandas as pd

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)

from plato_assets import norm_log, rank_score, FUNCTIONAL_MARKERS, AGING_HIGH, AGING_LOW  # noqa: E402

OUT = "/kaggle/working"
TMP = "/tmp/tms"
os.makedirs(OUT, exist_ok=True)
os.makedirs(TMP, exist_ok=True)
LOG_LINES = []


def log(msg):
    print(msg, flush=True)
    LOG_LINES.append(str(msg))


# ---------------------------------------------------------------- 1. figshare droplet 肝 h5ad
import requests  # noqa: E402

log("== 1. figshare article 枚举 ==")
r = requests.get("https://api.figshare.com/v2/articles/12654728", timeout=60)
r.raise_for_status()
files = r.json().get("files", [])
liver = [f for f in files if "Liver" in f["name"] or "liver" in f["name"]]
for f in liver:
    log(f"  id={f['id']} size={f['size']/1e6:.1f}MB name={f['name']}")
droplet = next(f for f in liver if "droplet" in f["name"].lower()
               and "official" in f["name"].lower())
dst = f"{TMP}/droplet_liver.h5ad"
if not os.path.exists(dst):
    subprocess.run(["wget", "-q", "-O", dst,
                    f"https://ndownloader.figshare.com/files/{droplet['id']}"], check=True)
log(f"downloaded: {dst} {os.path.getsize(dst)/1e6:.1f}MB")

# ---------------------------------------------------------------- 2. S3 权威元数据
meta_path = f"{TMP}/tms_meta.csv"
if not os.path.exists(meta_path):
    subprocess.run(["wget", "-q", "-O", meta_path,
                    "https://czb-tabula-muris-senis.s3.us-west-2.amazonaws.com/Metadata/"
                    "tabula-muris-senis-full-metadata.csv"], check=True)
meta = pd.read_csv(meta_path, low_memory=False)
meta["cell"] = meta["cell"].astype(str)

# ---------------------------------------------------------------- 3. h5ad 解析（试点同款 parse_h5ad）
import h5py  # noqa: E402


def _dec(x):
    if isinstance(x, bytes):
        return x.decode("utf-8", errors="replace")
    return x


def parse_h5ad(path):
    diag = []
    with h5py.File(path, "r") as f:
        diag.append(f"root keys: {sorted(f.keys())}")
        use_raw = "raw.X" in f and "raw.var" in f
        x_node = f["raw.X"] if use_raw else f["X"]
        var_node = f["raw.var"] if use_raw else f["var"]
        diag.append(f"use_raw={use_raw}")
        var_names = None
        if isinstance(var_node, h5py.Dataset):
            names = var_node.dtype.names or []
            for cand in ["_index", "index", "gene", "gene_ids"]:
                if cand in names:
                    var_names = [_dec(v) for v in var_node[cand]]
                    break
        elif isinstance(var_node, h5py.Group):
            for cand in ["_index", "index", "gene", "gene_ids"]:
                if cand in var_node:
                    var_names = [_dec(v) for v in var_node[cand][()]]
                    break
        obs_cols, index = {}, None
        obs = f.get("obs")
        if isinstance(obs, h5py.Dataset):
            names = obs.dtype.names or []
            diag.append(f"obs Dataset fields: {names} rows={obs.shape[0]}")
            for nm in names:
                try:
                    obs_cols[nm] = np.array([_dec(v) for v in obs[nm]], dtype=object)
                except Exception as e:  # noqa: BLE001
                    diag.append(f"obs field '{nm}' unreadable: {e}")
            for cand in ["_index", "index"]:
                if cand in obs_cols:
                    index = [str(v) for v in obs_cols.pop(cand)]
                    break
        elif isinstance(obs, h5py.Group):
            for k in obs.keys():
                sub = obs[k]
                if isinstance(sub, h5py.Group):
                    if "codes" in sub and "categories" in sub:
                        cats = [_dec(v) for v in sub["categories"][()]]
                        codes = sub["codes"][()]
                        obs_cols[k] = np.array([cats[c] if c >= 0 else None for c in codes],
                                               dtype=object)
                elif isinstance(sub, h5py.Dataset):
                    obs_cols[k] = np.array([_dec(v) for v in sub[()]], dtype=object)
            for cand in ["_index", "index"]:
                if cand in obs_cols:
                    index = [str(v) for v in obs_cols.pop(cand)]
                    break
        if isinstance(x_node, h5py.Group):
            import scipy.sparse as sp
            data = x_node["data"][()]
            indices = x_node["indices"][()]
            indptr = x_node["indptr"][()]
            n_rows, n_cols = len(indptr) - 1, (len(var_names) if var_names
                                              else int(indices.max()) + 1)
            shp = x_node.attrs.get("shape") or x_node.attrs.get("h5sparse_shape")
            if shp is not None:
                n_rows, n_cols = int(shp[0]), int(shp[1])
            X = sp.csr_matrix((data, indices, indptr), shape=(n_rows, n_cols))
            diag.append(f"X: sparse csr shape={X.shape}")
        else:
            X = np.asarray(x_node[()])
            diag.append(f"X: dense shape={X.shape}")
    return {"obs_cols": obs_cols, "index": index, "var_names": var_names,
            "X": X, "diag": diag}


log("\n== 2. 解析 droplet 肝 h5ad ==")
d = parse_h5ad(dst)
for line in d["diag"]:
    log("  " + line)
n_cells = d["X"].shape[0]
idx = pd.Index([str(s) for s in (d["index"] if d["index"] else range(n_cells))], name="cell_id")
obs = pd.DataFrame(d["obs_cols"], index=idx)

# S3 权威标签 join（试点同款：droplet cell 列精确匹配 1.0000）
meta_cell_arr = meta["cell"].astype(str).values
exact = {c: i for i, c in enumerate(meta_cell_arr)}
key_src = (obs["cell"].astype(str).values if "cell" in obs.columns
           else np.array([str(s) for s in idx]))
rows = np.array([exact.get(k, -1) for k in key_src])
match_rate = float((rows >= 0).mean())
log(f"S3 join (cell 列精确): match_rate={match_rate:.4f}")
if match_rate <= 0.9:
    log("FATAL: join 失败——打印 key 样本")
    log(f"  obs key[:3]: {key_src[:3].tolist()}")
    log(f"  meta cell[:3]: {meta_cell_arr[:3].tolist()}")
    sys.exit(1)
sub = meta.iloc[rows[rows >= 0]]
for c in ["mouse.id", "age", "sex", "cell_ontology_class"]:
    obs[c] = ""
    obs.iloc[rows >= 0, obs.columns.get_loc(c)] = sub[c].astype(str).values

obs["age_m"] = obs["age"].astype(str).str.replace("m", "", regex=False).astype(int)
obs["_row"] = np.arange(n_cells)
labels = obs["cell_ontology_class"].astype(str)
log(f"cell types: {labels.value_counts().to_dict()}")

# ---------------------------------------------------------------- 4. 逐细胞类型伪批量 + 评分（描述性）
gi = {str(g): i for i, g in enumerate(d["var_names"])}
up = {str(g).upper(): i for i, g in enumerate(d["var_names"])}


def map_genes(genes):
    out = []
    for g in genes:
        if g in gi:
            out.append(gi[g])
        elif g.upper() in up:
            out.append(up[g.upper()])
    return out


func_names = [d["var_names"][i] for i in map_genes(list(FUNCTIONAL_MARKERS))]
ag_hi_names = [d["var_names"][i] for i in map_genes(list(AGING_HIGH))]
ag_lo_names = [d["var_names"][i] for i in map_genes(list(AGING_LOW))]
log(f"func coverage {len(func_names)}/{len(FUNCTIONAL_MARKERS)}; "
    f"aging hi {len(ag_hi_names)}/{len(AGING_HIGH)} lo {len(ag_lo_names)}/{len(AGING_LOW)}")

X = d["X"]
animal_rows = []
log("\n== 3. 逐细胞类型伪批量（≥100 细胞/动物计入主表；<100 仅记录）==")
for ctype, cnt_label in labels.value_counts().items():
    sub_obs = obs[labels == ctype]
    for aid_, g in sub_obs.groupby("mouse.id"):
        if len(g) < 100:
            animal_rows.append({"cell_type": ctype, "animal": aid_,
                                "age_m": int(g["age_m"].iloc[0]), "sex": str(g["sex"].iloc[0]),
                                "n_cells": len(g), "included": False,
                                "func_score": np.nan, "aging_score": np.nan})
            continue
        if hasattr(X, "indptr"):
            vec = np.asarray(X[g["_row"].values].sum(axis=0)).ravel()
        else:
            vec = X[g["_row"].values].sum(axis=0)
        animal_rows.append({"cell_type": ctype, "animal": aid_,
                            "age_m": int(g["age_m"].iloc[0]), "sex": str(g["sex"].iloc[0]),
                            "n_cells": len(g), "included": True,
                            "func_score": np.nan, "aging_score": np.nan,
                            "_vec": vec})

pool_tbl = pd.DataFrame([{k: v for k, v in r.items() if k != "_vec"}
                         for r in animal_rows])
pool_tbl.to_csv(f"{OUT}/liver_celltype_per_animal.csv", index=False)
log(f"pools: {len(animal_rows)} (included {int(pool_tbl.included.sum())})")

# 已纳入池统一评分（genes × pools 一次性矩阵）
scored = [r for r in animal_rows if r.get("_vec") is not None]
if scored:
    mat = np.vstack([r["_vec"] for r in scored]).T.astype(np.float64)
    mat_log = norm_log(mat)
    gene_names = [str(g) for g in d["var_names"]]
    s_func = rank_score(mat_log, gene_names, func_names, None)
    s_ag = rank_score(mat_log, gene_names, ag_hi_names, ag_lo_names)
    for r, sf, sa in zip(scored, s_func, s_ag):
        r["func_score"], r["aging_score"] = sf, sa
pool_full = pd.DataFrame([{k: v for k, v in r.items() if k != "_vec"} for r in animal_rows])
pool_full.to_csv(f"{OUT}/liver_celltype_per_animal_scored.csv", index=False)

# ---------------------------------------------------------------- 5. 逐细胞类型逐年龄汇总 + 轨迹图（描述性）
main = pool_full[pool_full.included == True]  # noqa: E712
summ = (main.groupby(["cell_type", "age_m"])
        .agg(n_animals=("animal", "count"), func_mean=("func_score", "mean"),
             func_sd=("func_score", "std"), ag_mean=("aging_score", "mean"),
             n_cells_mean=("n_cells", "mean")).round(2).reset_index())
summ.to_csv(f"{OUT}/liver_celltype_func_by_age.csv", index=False)
log("\n== per-celltype per-age func (droplet liver, included pools) ==")
log(summ.to_string(index=False))

# 肝细胞行（用户口径 3：1→21m 平坦 4383–4956）
hep = summ[summ.cell_type == "hepatocyte"]
if len(hep):
    log(f"\nhepatocyte func by age (M2 试点口径 4383–4956 平坦，本模块复核):")
    log(hep.to_string(index=False))

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    top_types = (main.groupby("cell_type")["n_cells"].sum()
                 .sort_values(ascending=False).head(8).index.tolist())
    ncol = 4
    nrow = int(np.ceil(len(top_types) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4 * ncol, 3 * nrow), squeeze=False)
    for ax, ctype in zip(axes.flat, top_types):
        g = main[main.cell_type == ctype]
        agg = g.groupby("age_m")["func_score"].agg(["mean", "std", "count"])
        ax.errorbar(agg.index, agg["mean"], yerr=agg["std"], fmt="o-", ms=4, capsize=3)
        for _, r in g.iterrows():
            ax.plot(r["age_m"], r["func_score"], ".", color="#bbbbbb", ms=3)
        ax.set_title(f"{ctype} (n_animals={agg['count'].sum()})", fontsize=9)
        ax.set_xlabel("age (months)"); ax.set_ylabel("func score (pooled)")
    for ax in axes.flat[len(top_types):]:
        ax.axis("off")
    fig.suptitle("M3 descriptive: droplet liver — func trajectory by cell type "
                 "(pooled per animal, >=100 cells)", fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{OUT}/liver_celltype_func_trajectories.png", dpi=150)
    log("\nsaved liver_celltype_func_trajectories.png")
except Exception as e:  # noqa: BLE001
    log(f"plot skipped: {e}")

with open(f"{OUT}/structure_report.txt", "w") as fh:
    fh.write("\n".join(LOG_LINES))
log("\nDONE (descriptive module only — no verdicts, no gates)")
