# M5 验证集回放 #2：Tabula Sapiens v2（描述性，split_lock §2.2）
#
# 锁定预测（回放前不得修改）：
# - P1（定位限定）：只作衰老侧描述性回放；change-point/分段回归估计预期"不可判"——预期内结局
# - P2（方向性 sanity）：>60 岁供者组织功能标志评分不高于 <40 岁供者（方向性，无显著性门槛；
#   null 可接受，不作通过/失败判定）
# - 判读规则：仅记录描述性输出；不进入任何"验证通过/失败"结论
#
# v4 偏差修正：figshare 27921984 为逐组织 28 个 h5ad（v4 错选 Bladder 单文件）；
# 本版选肾/肺/脾/肝四组织（肾/肺/脾 = Calico 同组织对照，肝 = func 标志同源组织）；
# 基因匹配加大小写折叠（v4 直配 aging 0+2/600 → 人-鼠符号大小写差异）。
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

from plato_assets import (norm_log, rank_score, plateau_verdict, FUNCTIONAL_MARKERS,  # noqa: E402
                          AGING_HIGH, AGING_LOW)

OUT = "/kaggle/working"
TMP = "/tmp/ts"
os.makedirs(OUT, exist_ok=True)
os.makedirs(TMP, exist_ok=True)
LOG_LINES = []


def log(msg):
    print(msg, flush=True)
    LOG_LINES.append(str(msg))


TISSUE_SELECTION = ["Kidney", "Lung", "Spleen", "Liver"]

# ---------------------------------------------------------------- 1. figshare 枚举 + 选文件
import requests  # noqa: E402

log("== 1. figshare TS v2 article 27921984 枚举 ==")
r = requests.get("https://api.figshare.com/v2/articles/27921984", timeout=60)
r.raise_for_status()
files = r.json().get("files", [])
sel_files = []
for t in TISSUE_SELECTION:
    hit = next((f for f in files if f["name"].lower().startswith(t.lower() + "_tsp")), None)
    if hit:
        sel_files.append((t, hit))
        log(f"  {t}: {hit['name']} {hit['size']/1e9:.2f}GB")
    else:
        log(f"  {t}: 未找到——FATAL")
if len(sel_files) < len(TISSUE_SELECTION):
    log("FATAL: 组织文件不齐")
    sys.exit(1)

# ---------------------------------------------------------------- 2. h5py 直读
import h5py  # noqa: E402
import scipy.sparse as sp  # noqa: E402


def _dec(x):
    return x.decode("utf-8", errors="replace") if isinstance(x, bytes) else x


def read_h5ad_parts(path):
    obs_cols, index, var_names = {}, None, None
    xsp = {}
    with h5py.File(path, "r") as f:
        var_node = f["var"]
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
        obs = f.get("obs")
        if isinstance(obs, h5py.Dataset):
            for nm in (obs.dtype.names or []):
                try:
                    obs_cols[nm] = np.array([_dec(v) for v in obs[nm]], dtype=object)
                except Exception:  # noqa: BLE001
                    pass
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
        xn = f["X"]
        shp = xn.attrs.get("shape")
        if shp is None:
            shp = xn.attrs.get("h5sparse_shape")
        xsp = {"data": xn["data"][()], "indices": xn["indices"][()],
               "indptr": xn["indptr"][()],
               "shape": tuple(int(x) for x in shp) if shp is not None else None,
               "sample_vals": np.asarray(xn["data"][:200], dtype=float)}
    return obs_cols, index, var_names, xsp


pool_rows = []
for tissue_tag, finfo in sel_files:
    dst = f"{TMP}/{tissue_tag}.h5ad"
    if not os.path.exists(dst):
        log(f"\n== 下载 {tissue_tag}: {finfo['name']} {finfo['size']/1e9:.2f}GB ==")
        subprocess.run(["wget", "-q", "-O", dst,
                        f"https://ndownloader.figshare.com/files/{finfo['id']}"],
                       check=True, timeout=7200)
    log(f"\n== 2. {tissue_tag} 结构 ==")
    obs_cols, obs_index, var_names, xsp = read_h5ad_parts(dst)
    n_obs = (len(obs_index) if obs_index is not None
             else (xsp["shape"][0] if xsp.get("shape") is not None else None))
    log(f"n_obs={n_obs} n_var={len(var_names)} X nnz={len(xsp['data'])} "
        f"X sample vals={np.round(xsp['sample_vals'][:10], 2).tolist()}")
    iv = xsp["sample_vals"]
    if np.all(np.abs(iv - np.round(iv)) < 1e-3):
        log("  X 值核查：近似整数 → 按原始计数求和")
    else:
        log("  WARNING: X 非整数（可能已归一化）——伪批量 sum 语义存疑，描述性照跑并记录")

    obs = pd.DataFrame({k: obs_cols[k] for k in ["donor", "tissue", "age",
                                                 "cell_ontology_class"] if k in obs_cols})
    obs["__i"] = np.arange(n_obs)
    obs["donor"] = obs["donor"].astype(str)
    obs["tissue"] = obs["tissue"].astype(str)
    obs["age_num"] = pd.to_numeric(obs["age"].astype(str).str.extract(r"(\d+\.?\d*)")[0],
                                   errors="coerce")
    log(f"  donors×ages: {obs.groupby('donor')['age_num'].first().to_dict()}")

    groups = obs.groupby(["donor", "tissue"])["__i"].apply(list).to_dict()
    gi = {g: i for i, g in enumerate(var_names)}
    gi_up = {g.upper(): i for i, g in enumerate(var_names)}

    def map_names(genes):
        out = []
        for g in genes:
            if g in gi:
                out.append(g)
            elif g.upper() in gi_up:
                out.append(var_names[gi_up[g.upper()]])
        return out

    ag_hi = map_names(AGING_HIGH)
    ag_lo = map_names(AGING_LOW)
    func_g = map_names(FUNCTIONAL_MARKERS)
    log(f"  coverage (大小写折叠): aging {len(ag_hi)}+{len(ag_lo)}/600, "
        f"func {len(func_g)}/{len(FUNCTIONAL_MARKERS)}")

    # 原始计数层探测：layers 里找 counts 类键
    raw_layer = None
    with h5py.File(dst, "r") as f:
        if "layers" in f:
            lk = sorted(f["layers"].keys())
            log(f"  layers keys: {lk}")
            raw_layer = next((k for k in lk if "count" in k.lower()
                              or k.lower() in ("raw", "counts_raw")), None)
    log(f"  raw layer: {raw_layer}")

    n_var = len(var_names)
    # 池化矩阵源：有 counts 层用 counts，否则 X（非整数时语义降级已在上方记录）
    src_group = f"layers/{raw_layer}" if raw_layer else "X"
    with h5py.File(dst, "r") as f:
        node = f[src_group]
        shp = node.attrs.get("shape")
        if shp is None:
            shp = node.attrs.get("h5sparse_shape")
        data, indices, indptr = node["data"][()], node["indices"][()], node["indptr"][()]
        shp = tuple(int(x) for x in shp) if shp is not None else None
        log(f"  pool source: {src_group} shape={shp} nnz={len(data)} "
            f"vals={np.round(np.asarray(node['data'][:200], dtype=float)[:10], 2).tolist()}")
    rows_cells = (len(indptr) - 1 == n_obs)
    log(f"  orientation rows={'cells' if rows_cells else '转置?'}")
    if not rows_cells:
        log("  FATAL: 池化源非 cells×genes CSR")
        sys.exit(1)
    sums = {}
    CH = 100_000
    all_idx = np.concatenate([np.asarray(v) for v in groups.values()])
    gkey_of_row = {}
    for k, idxs in groups.items():
        for i in idxs:
            gkey_of_row[int(i)] = k
    for s in range(0, n_obs, CH):
        e = min(s + CH, n_obs)
        d0, d1 = int(indptr[s]), int(indptr[e])
        Xc = sp.csr_matrix((data[d0:d1], indices[d0:d1], indptr[s:e + 1] - indptr[s]),
                           shape=(e - s, n_var))
        keys_here = {}
        for rid in all_idx[(all_idx >= s) & (all_idx < e)]:
            keys_here.setdefault(gkey_of_row[int(rid)], []).append(int(rid) - s)
        for k, rows_g in keys_here.items():
            vec = np.asarray(Xc[np.sort(np.asarray(rows_g))].sum(axis=0)).ravel().astype(np.float64)
            sums[k] = vec if k not in sums else sums[k] + vec

    log(f"  == {tissue_tag} 评分 ==")
    for (donor, tiss), vec in sorted(sums.items()):
        m = norm_log(vec.reshape(-1, 1))
        s_ag = float(rank_score(m, var_names, ag_hi, ag_lo)[0])
        s_fn = (float(rank_score(m, var_names, func_g, None)[0]) if func_g else np.nan)
        age = float(obs.loc[obs["donor"] == donor, "age_num"].iloc[0])
        pool_rows.append({"donor": donor, "tissue": tissue_tag, "age": age,
                          "n_cells": len(groups[(donor, tiss)]),
                          "aging_score": round(s_ag, 1),
                          "func_score": round(s_fn, 1) if not np.isnan(s_fn) else np.nan})
        log(f"    {donor}/{tiss}: {len(groups[(donor, tiss)])} cells age={age} "
            f"ag={s_ag:.0f} fn={s_fn if not np.isnan(s_fn) else 'NA'}")
    del obs, obs_cols, xsp, sums

pool = pd.DataFrame(pool_rows)
pool.to_csv(f"{OUT}/ts_scores_per_donor_tissue.csv", index=False)
cov = pd.DataFrame([{"tissue": t, "n_donors": int((pool.tissue == t).sum())}
                    for t in TISSUE_SELECTION])
cov.to_csv(f"{OUT}/ts_tissue_donor_counts.csv", index=False)

# ---------------------------------------------------------------- 3. P1：描述性结构判定（预期不可判）
log("\n== 3. P1 描述性结构判定（预期不可判，仅记录）==")
p1_rows = []
for tissue, g in pool.groupby("tissue"):
    if g["age"].notna().sum() < 4:
        p1_rows.append({"tissue": tissue, "n_donors": len(g),
                        "verdict": "inestimable_too_few_donors_with_age", "note": ""})
        continue
    gg = g.dropna(subset=["age"]).sort_values("age")
    v = plateau_verdict(gg["age"].values.astype(float),
                        gg["aging_score"].values.astype(float), n_breaks=1,
                        n_boot=4000, seed=20261211)
    p1_rows.append({"tissue": tissue, "n_donors": len(gg), "verdict": v.verdict,
                    "note": "; ".join(v.reasons)[:120]})
p1 = pd.DataFrame(p1_rows)
p1.to_csv(f"{OUT}/ts_p1_structure_descriptive.csv", index=False)
log(p1.to_string(index=False))

# ---------------------------------------------------------------- 4. P2：>60 vs <40 方向性 sanity（无判定）
log("\n== 4. P2 方向性 sanity（>60 vs <40，null 可接受，不判定）==")
p2_rows = []
for tissue, g in pool.groupby("tissue"):
    for col, tag in [("func_score", "func"), ("aging_score", "aging")]:
        y = g[(g.age < 40) & g[col].notna()][col]
        o = g[(g.age > 60) & g[col].notna()][col]
        if len(y) and len(o):
            p2_rows.append({"tissue": tissue, "score": tag, "n_young": len(y), "n_old": len(o),
                            "mean_lt40": round(float(y.mean()), 1),
                            "mean_gt60": round(float(o.mean()), 1),
                            "gt60_not_higher": bool(o.mean() <= y.mean())})
        else:
            p2_rows.append({"tissue": tissue, "score": tag, "n_young": len(y), "n_old": len(o),
                            "mean_lt40": np.nan, "mean_gt60": np.nan,
                            "gt60_not_higher": None})
p2 = pd.DataFrame(p2_rows)
p2.to_csv(f"{OUT}/ts_p2_directional_sanity.csv", index=False)
log(p2.to_string(index=False))

with open(f"{OUT}/structure_report.txt", "w") as fh:
    fh.write("\n".join(LOG_LINES))
log("\nDONE (descriptive replay only; no pass/fail verdict)")
