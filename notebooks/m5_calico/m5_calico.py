# M5 验证集回放 #1：GSE132901（Calico murine aging cell atlas，肾/肺/脾）
#
# 锁定预测：docs/m1_split_lock.md §2.1（回放前不得修改）
# - P1（方向）：各组织各主要细胞类型的伪批量（按动物聚合）衰老轴评分 22–23 月 > 7–8 月
#   （复现发现集 TMS 同组织衰老侧方向）；P1 方向冲突 = 如实报告冲突，不回调
# - P2（范围限定）：本数据集不承载成熟完成点估计——仅 2 年龄点，只提供衰老端方向 sanity
# - P3（技术重复）：每动物×组织的 2 个 10x 库按动物合并为伪批量样本；不按库计重复
# - 一次性回放：基因集/评分/伪批量规则 = 发现集定稿口径（m2_method_registration §4）；
#   不迭代参数、不回调、不因结果不佳重跑
#
# v6 偏差修正：GEO RAW 与 Calico GCS h5ad 条码 join 率不均（0.03–0.90，有偏）——弃 join，
# 改用 GCS h5ad 作主通路（自带 animal/replicate/cell_type/pred_type/subtype 全套标签，
# 与 GEO RAW 各自独立处理，互为对照）；RAW.tar 仍做全组织伪批量（无标签依赖）作 P1 组织级对照。
import importlib.util
import os
import re
import subprocess
import sys
import tarfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
plato_assets = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = plato_assets
_spec.loader.exec_module(plato_assets)

from plato_assets import norm_log, rank_score, AGING_HIGH, AGING_LOW  # noqa: E402

OUT = "/kaggle/working"
TMP = "/tmp/calico"
os.makedirs(OUT, exist_ok=True)
os.makedirs(TMP, exist_ok=True)
LOG_LINES = []


def log(msg):
    print(msg, flush=True)
    LOG_LINES.append(str(msg))


TISSUES = ["Kidney", "Lung", "Spleen"]


def _dec(x):
    return x.decode("utf-8", errors="replace") if isinstance(x, bytes) else x


def read_h5ad_parts(path):
    """试点同款 h5py 解析：obs/var/X（含 layers 探查）。"""
    obs_cols, index, var_names = {}, None, None
    xs = {}
    with h5py.File(path, "r") as f:
        log(f"  root keys: {sorted(f.keys())}")
        var_node = f["var"]
        if isinstance(var_node, h5py.Dataset):
            for cand in ["_index", "index", "gene", "gene_ids"]:
                if cand in (var_node.dtype.names or []):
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
        xs = {"data": xn["data"][()], "indices": xn["indices"][()],
              "indptr": xn["indptr"][()],
              "shape": tuple(int(x) for x in shp) if shp is not None else None,
              "vals": np.asarray(xn["data"][:300], dtype=float)}
        if "layers" in f:
            log(f"  layers keys: {sorted(f['layers'].keys())}")
    return obs_cols, index, var_names, xs


def csr_sum_groups(xs, var_n, rows_by_group, n_rows):
    """CSR 分块行求和：{group: genes 向量}。xs 需含 data/indices/indptr。"""
    data, indices, indptr = xs["data"], xs["indices"], xs["indptr"]
    out = {}
    CH = 100_000
    for s in range(0, n_rows, CH):
        e = min(s + CH, n_rows)
        d0, d1 = int(indptr[s]), int(indptr[e])
        Xc = sp.csr_matrix((data[d0:d1], indices[d0:d1], indptr[s:e + 1] - indptr[s]),
                           shape=(e - s, var_n))
        for g, rr in rows_by_group.items():
            rr_in = np.sort(np.asarray([r - s for r in rr if s <= r < e]))
            if len(rr_in):
                vec = np.asarray(Xc[rr_in].sum(axis=0)).ravel()
                out[g] = vec.astype(np.float64) if g not in out else out[g] + vec
    return out


def _csr_rows_cells(data, indices, indptr, shape):
    """RAW 10x h5：indptr 行数判断取向，统一返回 cells×genes CSR。"""
    import scipy.sparse as sp
    n_r = len(indptr) - 1
    if n_r == shape[1]:
        return sp.csr_matrix((data, indices, indptr), shape=(shape[1], shape[0]))
    return sp.csc_matrix((data, indices, indptr), shape=shape).T.tocsr()


# ---------------------------------------------------------------- 1. GCS h5ad 主通路
import h5py  # noqa: E402

log("== 1. Calico MCA GCS h5ad（主通路，自带标签）==")
TISSUE_CODE = {"K": "Kidney", "L": "Lung", "S": "Spleen"}
ctype_pool = {}
raw_layer_all = {}
animal_vals_all = {}
for t in TISSUES:
    url = f"https://storage.googleapis.com/calico-website-mca-storage/{t.lower()}.h5ad"
    dst = f"{TMP}/{t.lower()}_mca.h5ad"
    r = subprocess.run(["wget", "-q", "-O", dst, url], timeout=900)
    if not (r.returncode == 0 and os.path.exists(dst) and os.path.getsize(dst) > 1e6):
        log(f"FATAL: {t} GCS h5ad 下载失败")
        sys.exit(1)
    log(f"\n-- {t} ({os.path.getsize(dst)/1e6:.0f}MB) --")
    obs_cols, obs_index, var_names, xs = read_h5ad_parts(dst)
    n_obs = len(obs_index) if obs_index is not None else xs["shape"][0]
    n_var = len(var_names)
    iv = xs["vals"]
    log(f"  n_obs={n_obs} n_var={n_var} X nnz={len(xs['data'])} "
        f"X vals={np.round(iv[:10], 2).tolist()}")
    log(f"  X 整数性: {'近似整数' if np.all(np.abs(iv - np.round(iv)) < 1e-3) else '非整数(已归一化)'}")
    raw_layer = None
    with h5py.File(dst, "r") as f:
        if "layers" in f:
            lk = sorted(f["layers"].keys())
            raw_layer = next((k for k in lk if "count" in k.lower()), None)
            if raw_layer:
                ln = f["layers"][raw_layer]
                lv = np.asarray(ln["data"][:300], dtype=float)
                log(f"  raw layer '{raw_layer}' vals={np.round(lv[:10], 2).tolist()}")
    animal_vals_all[t] = sorted(set(obs_cols["animal"].tolist()))
    log(f"  animal values: {animal_vals_all[t]}")
    for c in ["cell_type", "pred_type", "subtype", "age"]:
        vc = pd.Series(obs_cols[c].astype(str)).value_counts().head(8).to_dict()
        log(f"  {c}: {vc}")

    # 原始计数源：counts 层优先，否则 X（非整数时如实记录语义降级）
    if raw_layer:
        with h5py.File(dst, "r") as f:
            node = f["layers"][raw_layer]
            shp = node.attrs.get("shape")
            if shp is None:
                shp = node.attrs.get("h5sparse_shape")
            src = {"data": node["data"][()], "indices": node["indices"][()],
                   "indptr": node["indptr"][()],
                   "shape": tuple(int(x) for x in shp)}
            src_vals = np.asarray(node["data"][:300], dtype=float)
    else:
        src = xs
        src_vals = iv
    log(f"  池化源: {'layers/' + raw_layer if raw_layer else 'X'} "
        f"整数字性={np.all(np.abs(src_vals - np.round(src_vals)) < 1e-3)}")
    rows_cells = (len(src["indptr"]) - 1 == n_obs)
    if not rows_cells:
        log(f"  FATAL: 池化源非 cells×genes")
        sys.exit(1)

    # 行分组：(age_group, animal, pred_type)。age 编码 0/1 → 假设 0=young(7-8m) 1=old(22-23m)
    # （标准编码；GCS 对象无 Y/O 命名，假设如实记录。cell-type 标签为数据集自带数字簇划分，
    # 命名级标签不可得——P1 操作化为簇级细胞群体，报告声明）
    ct_cross = pd.crosstab(obs_cols["animal"].astype(str), obs_cols["age"].astype(str))
    log(f"  animal×age crosstab:\n{ct_cross.to_string()}")
    for c in ["cell_type", "pred_type", "subtype", "age"]:
        if c in obs_cols:
            vc = pd.Series(obs_cols[c].astype(str)).value_counts().head(8).to_dict()
            log(f"  {c}: {vc}")
    age_raw = obs_cols["age"].astype(str)
    if not set(np.unique(age_raw)) <= {"0", "1"}:
        log(f"  FATAL: age 出现非 0/1 值: {sorted(set(np.unique(age_raw)))}")
        sys.exit(1)
    age_group = np.where(age_raw == "0", "young", "old")
    lab = obs_cols["pred_type"].astype(str)
    ani = obs_cols["animal"].astype(str)
    rows_by_group = {}
    for i in range(n_obs):
        key = (f"{ani[i]}_{age_group[i]}", age_group[i], lab[i])
        if key not in rows_by_group:
            rows_by_group[key] = []
        rows_by_group[key].append(i)
    sums = csr_sum_groups(src, n_var, rows_by_group, n_obs)
    for (akey, grp, lab_), vec in sums.items():
        ctype_pool[(akey, grp, t, lab_)] = vec
    log(f"  pools: {len(sums)} (animal_age×pred_type)")
    del src, xs

# ---------------------------------------------------------------- 2. RAW.tar 全组织伪批量（P3，无标签对照）
log("\n== 2. GEO RAW.tar 全组织伪批量（P3 按动物合并技术重复）==")
tar_path = f"{TMP}/GSE132901_RAW.tar"
if not os.path.exists(tar_path):
    subprocess.run(["wget", "-q", "-O", tar_path,
                    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132901/suppl/"
                    "GSE132901_RAW.tar"], check=True)
log(f"RAW.tar {os.path.getsize(tar_path)/1e6:.1f}MB")
with tarfile.open(tar_path) as tf:
    names = tf.getnames()
    tf.extractall(TMP)
log(f"h5 files ({len(names)})")
agg = {}
var_names_raw = None
for n in sorted(names):
    b = os.path.basename(n)
    mo = re.search(r"_(Y|O)(\d)([KLS])(\d)_", b, re.I)
    if mo is None:
        log(f"FATAL: 文件名不符合已知格式: {b}")
        sys.exit(1)
    grp = {"y": "young", "o": "old"}[mo.group(1).lower()]
    aid_, tissue = f"{mo.group(1).upper()}{mo.group(2)}", TISSUE_CODE[mo.group(3).upper()]
    with h5py.File(os.path.join(TMP, n), "r") as f:
        root = f["matrix"] if "matrix" in f else f
        shape = tuple(int(x) for x in root["shape"][()])
        data, indices, indptr = root["data"][()], root["indices"][()], root["indptr"][()]
        if var_names_raw is None:
            var_names_raw = [_dec(x) for x in root["features"]["name"][()]]
        X = _csr_rows_cells(data, indices, indptr, shape)
        n_cells = shape[1]
    key = (aid_, tissue)
    vec = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    if key not in agg:
        agg[key] = {"age_group": grp, "sum": vec, "n_cells": n_cells, "n_files": 1}
    else:
        agg[key]["sum"] += vec
        agg[key]["n_cells"] += n_cells
        agg[key]["n_files"] += 1
    del X
    log(f"  {b}: {shape[1]} cells × {shape[0]} genes → {aid_}/{tissue}")
log(f"units: {len(agg)} animal×tissue; files/unit={sorted({v['n_files'] for v in agg.values()})}")


# ---------------------------------------------------------------- 3. 评分（发现集定稿口径）
log("\n== 3. 评分 ==")


def score_vec(v, gene_names, gi_up, ag_hi_n, ag_lo_n):
    m = norm_log(v.reshape(-1, 1))
    return float(rank_score(m, gene_names, ag_hi_n, ag_lo_n)[0])


def map_names(gene_names, genes):
    gi = {g: i for i, g in enumerate(gene_names)}
    gi_up = {g.upper(): i for i, g in enumerate(gene_names)}
    out = []
    for g in genes:
        if g in gi:
            out.append(g)
        elif g.upper() in gi_up:
            out.append(gene_names[gi_up[g.upper()]])
    return out


# GCS 侧：按 tissue 缓存 var_names（避免重复读文件）
mapped = {}
for t in TISSUES:
    dst = f"{TMP}/{t.lower()}_mca.h5ad"
    obs_cols, obs_index, var_names, xs = read_h5ad_parts(dst)
    mapped[t] = var_names
gcs_scores = []
for (aid_, grp, tissue, lab_), vec in ctype_pool.items():
    vn = mapped[tissue]
    ag_hi_n = map_names(vn, AGING_HIGH)
    ag_lo_n = map_names(vn, AGING_LOW)
    s = score_vec(vec, vn, None, ag_hi_n, ag_lo_n)
    gcs_scores.append({"animal": aid_, "age_group": grp, "tissue": tissue,
                       "cell_pop": lab_, "aging_score": round(s, 1)})
ct = pd.DataFrame(gcs_scores)
ct.to_csv(f"{OUT}/calico_celltype_scores_per_animal.csv", index=False)
log(f"GCS cell-pop pools scored: {len(ct)}")

# 全组织（RAW 口径）
whole_rows = []
for (aid_, tissue), v in agg.items():
    ag_hi_n = map_names(var_names_raw, AGING_HIGH)
    ag_lo_n = map_names(var_names_raw, AGING_LOW)
    s = score_vec(v["sum"], var_names_raw, None, ag_hi_n, ag_lo_n)
    whole_rows.append({"animal": aid_, "age_group": v["age_group"], "tissue": tissue,
                       "n_cells": v["n_cells"], "aging_score": round(s, 1)})
whole = pd.DataFrame(whole_rows)
whole.to_csv(f"{OUT}/calico_whole_tissue_scores.csv", index=False)
log("\nwhole-tissue pseudobulk (RAW):")
log(whole.pivot_table(index="tissue", columns="age_group",
                      values="aging_score", aggfunc="mean").round(1).to_string())

# ---------------------------------------------------------------- 4. P1 判定（锁定预测逐条）
log("\n== 4. P1 判定 ==")
# 主要细胞群体操作化（回放前声明）：两年龄组各 ≥2 动物有池
main_pops = ct.groupby(["tissue", "cell_pop"])["animal"].nunique().reset_index()
groups_ct = ct.groupby(["tissue", "cell_pop", "age_group"])["animal"].nunique().unstack()
main_set = [k for k, r in groups_ct.iterrows()
            if r.get("young", 0) >= 2 and r.get("old", 0) >= 2]
log(f"主要细胞群体（两年龄组各 ≥2 动物有池）n={len(main_set)}")

verdict_rows = []
for (tissue, lab_) in sorted(main_set):
    g = ct[(ct.tissue == tissue) & (ct.cell_pop == lab_)]
    y = g[g.age_group == "young"]["aging_score"]
    o = g[g.age_group == "old"]["aging_score"]
    verdict_rows.append({"tissue": tissue, "cell_pop": lab_,
                         "young_mean": round(float(y.mean()), 1),
                         "old_mean": round(float(o.mean()), 1),
                         "direction": "old>young" if o.mean() > y.mean() else "old<young"})
pv = pd.DataFrame(verdict_rows)
pv.to_csv(f"{OUT}/calico_p1_celltype_directions.csv", index=False)
log(pv.to_string(index=False))
n_up = int((pv.direction == "old>young").sum())
n_down = int((pv.direction == "old<young").sum())
p1_ct = "PASS_all_up" if n_down == 0 else f"CONFLICT_{n_down}down_{n_up}up"
wt = whole.pivot_table(index="tissue", columns="age_group", values="aging_score", aggfunc="mean")
p1_wt = "PASS_all_tissues_up" if bool((wt["old"] > wt["young"]).all()) else "CONFLICT"
log(f"\nP1 cell-pop level: {n_up} up / {n_down} down → {p1_ct}")
log(f"P1 whole-tissue level: → {p1_wt}")

pd.DataFrame([
    {"prediction": "P1_celltype", "verdict": p1_ct, "n_up": n_up, "n_down": n_down,
     "n_main_celltypes": len(pv)},
    {"prediction": "P1_whole_tissue", "verdict": p1_wt},
    {"prediction": "P2_no_change_point", "verdict": "recorded_by_design"},
    {"prediction": "P3_tech_rep_merge", "verdict": "executed"}]
).to_csv(f"{OUT}/calico_locked_predictions.csv", index=False)

with open(f"{OUT}/structure_report.txt", "w") as fh:
    fh.write("\n".join(LOG_LINES))
log("\nDONE (one-shot replay; no iteration, no callback)")
