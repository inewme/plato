# 任务 1（M3 任务书裁决 2 修正版）：TMS scRNA func 试点——肝，droplet/FACS 分平台
#
# 判据（冻结来源，先于结果 commit 登记）：
# - m3_task_order.md 裁决 2【plato 修正】：池化层 LOO vs δ_bio，同构 bulk 层口径
# - m2_method_registration.md §3.2：δ_noise = 逐年龄（n>=3 动物）留一均值 SD 的跨年龄最大值；
#   δ_bio = 0.10 × |末龄均分 − 首龄均分|；Go 要求 func 池化层 max(δ_noise) < δ_bio
# - 方向 sanity：func 评分随年龄下降（ρ<0）、aging 评分上升（ρ>0）——descriptive（年龄点稀疏）
# - 伪批量：肝 hepatocyte（cell_ontology_class），每动物 >=100 细胞；平台=批次不合并
# - LOO 可算年龄组（任务书冻结口径，含雌性，性组成单列报告）：
#   droplet 3m/30m（n=3/3），FACS 3m/18m（n=4/3）——其余年龄组 n<3 不可判，如实记录
# - 预期先验：单细胞 6-15 月无任何平台覆盖，判"不可判"概率高——照常执行
#
# 数据：figshare 逐组织 h5ad（官方 processed annotations，旧格式，重诊断处理）
#       + S3 full-metadata.csv（权威标签，join 兜底）
import importlib.util
import json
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


# ---------------------------------------------------------------- 1. figshare 文件枚举
import requests  # noqa: E402

log("== 1. figshare article 枚举 ==")
files = []
for aid in [12654728]:  # v1 搜索核实：'Tabula Muris Senis Data Objects'（12654328 是错误记忆）
    try:
        r = requests.get(f"https://api.figshare.com/v2/articles/{aid}", timeout=60)
        r.raise_for_status()
        art = r.json()
        log(f"article {aid}: '{art.get('title')}' n_files={len(art.get('files', []))}")
        files += art.get("files", [])
    except Exception as e:  # noqa: BLE001
        log(f"article {aid} FAILED: {e}")
if not files:
    # 兜底：figshare 搜索
    try:
        r = requests.post("https://api.figshare.com/v2/articles/search",
                          json={"search_for": "Tabula Muris Senis Data Objects"}, timeout=60)
        for a in r.json()[:5]:
            log(f"search hit: id={a['id']} title={a['title']}")
            ra = requests.get(f"https://api.figshare.com/v2/articles/{a['id']}", timeout=60)
            files += ra.json().get("files", [])
    except Exception as e:  # noqa: BLE001
        log(f"search FAILED: {e}")

liver = [f for f in files if "Liver" in f["name"] or "liver" in f["name"]]
log(f"liver candidates ({len(liver)}):")
for f in liver:
    log(f"  id={f['id']} size={f['size']/1e6:.1f}MB name={f['name']}")

def pick(pattern_pref):
    for pat in pattern_pref:
        hits = [f for f in liver if pat in f["name"]]
        if hits:
            return hits[0]
    return None

sel = {
    "droplet": pick(["droplet-processed-official-annotations-Liver",
                     "droplet-10x-processed-official-annotations-Liver"]),
    "facs": pick(["facs-processed-official-annotations-Liver",
                  "facs-1e4-level-1-annotations-Liver",
                  "facs-1m-level-1-annotations-Liver"]),
}
log(f"selected: { {k: (v['name'] if v else None) for k, v in sel.items()} }")
if any(v is None for v in sel.values()):
    log("FATAL: liver h5ad 未找齐——检查上面 liver candidates 列表再迭代")
    sys.exit(1)

for meth, f in sel.items():
    dst = f"{TMP}/{meth}.h5ad"
    if not os.path.exists(dst):
        subprocess.run(["wget", "-q", "-O", dst,
                        f"https://ndownloader.figshare.com/files/{f['id']}"], check=True)
    log(f"downloaded {meth}: {dst} {os.path.getsize(dst)/1e6:.1f}MB")

# ---------------------------------------------------------------- 2. S3 权威元数据
log("== 2. S3 full-metadata.csv ==")
meta_path = f"{TMP}/tms_meta.csv"
if not os.path.exists(meta_path):
    subprocess.run(["wget", "-q", "-O", meta_path,
                    "https://czb-tabula-muris-senis.s3.us-west-2.amazonaws.com/Metadata/"
                    "tabula-muris-senis-full-metadata.csv"], check=True)
meta = pd.read_csv(meta_path, low_memory=False)
log(f"metadata {meta.shape} cols={list(meta.columns)}")
meta["cell"] = meta["cell"].astype(str)
cell2row = {c: i for i, c in enumerate(meta["cell"].values)}
# 兜底映射：按后缀（droplet barcodes 可能带样本前缀差异）
meta_cell_arr = meta["cell"].values

# ---------------------------------------------------------------- 3. h5ad 解析（旧格式重诊断）
import h5py  # noqa: E402


def _dec(x):
    if isinstance(x, bytes):
        return x.decode("utf-8", errors="replace")
    return x


def parse_h5ad(path):
    """返回 dict: obs_cols{name->np.array}, index(list), var_names, X(csr or dense), used_raw, diag"""
    diag = []
    with h5py.File(path, "r") as f:
        diag.append(f"root keys: {sorted(f.keys())}")
        # 优先 raw.X（官方 processed 的 X 是 log 归一化；raw 才是计数）
        use_raw = "raw.X" in f and "raw.var" in f
        x_node = f["raw.X"] if use_raw else f["X"]
        var_node = f["raw.var"] if use_raw else f["var"]
        diag.append(f"use_raw={use_raw}")
        # var（基因名；旧格式复合 Dataset 的字段名为 'index'）
        var_names = None
        if isinstance(var_node, h5py.Dataset):
            names = var_node.dtype.names or []
            diag.append(f"var Dataset fields: {names}")
            for cand in ["_index", "index", "gene", "gene_ids"]:
                if cand in names:
                    var_names = [_dec(v) for v in var_node[cand]]
                    break
        elif isinstance(var_node, h5py.Group):
            diag.append(f"var Group keys: {sorted(var_node.keys())}")
            for cand in ["_index", "index", "gene", "gene_ids"]:
                if cand in var_node:
                    var_names = [_dec(v) for v in var_node[cand][()]]
                    break
        # obs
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
            diag.append(f"obs Group keys: {sorted(obs.keys())}")
            for k in obs.keys():
                sub = obs[k]
                if isinstance(sub, h5py.Group):
                    if "codes" in sub and "categories" in sub:
                        cats = [_dec(v) for v in sub["categories"][()]]
                        codes = sub["codes"][()]
                        obs_cols[k] = np.array([cats[c] if c >= 0 else None for c in codes],
                                               dtype=object)
                    else:
                        diag.append(f"obs/{k}: Group 无 codes/categories，跳过 keys={sorted(sub.keys())}")
                elif isinstance(sub, h5py.Dataset):
                    obs_cols[k] = np.array([_dec(v) for v in sub[()]], dtype=object)
            for cand in ["_index", "index"]:
                if cand in obs_cols:
                    index = [str(v) for v in obs_cols.pop(cand)]
                    break
        else:
            diag.append("obs 缺失!")
        if "layers" in f:
            diag.append(f"layers: {sorted(f['layers'].keys())}")
        # X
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
            diag.append(f"X: sparse csr shape={X.shape} dtype={X.dtype}")
        else:
            X = np.asarray(x_node[()])
            diag.append(f"X: dense shape={X.shape} dtype={X.dtype}")
    return {"obs_cols": obs_cols, "index": index, "var_names": var_names,
            "X": X, "used_raw": use_raw, "diag": diag}


def sample_vals(X, n=20):
    v = np.asarray(X[:5, :5]).ravel() if not hasattr(X, "data") else X.data[:100]
    v = np.asarray(v, dtype=float)
    return np.round(v[:n], 3).tolist()


# ---------------------------------------------------------------- 4. 逐平台解析 + join + 伪批量
results = {}
for meth, path in [("droplet", f"{TMP}/droplet.h5ad"), ("facs", f"{TMP}/facs.h5ad")]:
    log(f"\n== 4. {meth}: 解析 {os.path.basename(path)} ==")
    d = parse_h5ad(path)
    for line in d["diag"]:
        log("  " + line)
    log(f"  X sample values: {sample_vals(d['X'])}")
    log(f"  obs cols: {sorted(d['obs_cols'].keys())}")
    if d["index"]:
        log(f"  index[:3]: {d['index'][:3]}")
    n_cells = d["X"].shape[0]
    if d["var_names"] is None:
        log(f"  FATAL: var 基因名未解析出——X.shape={d['X'].shape}")
        sys.exit(1)
    log(f"  var_names[:5]: {d['var_names'][:5]} n_genes={len(d['var_names'])}")

    # 标签来源：obs 自带列优先，缺失列由 metadata join 兜底
    idx = pd.Index([str(s) for s in (d["index"] if d["index"] else range(n_cells))],
                   name="cell_id")
    obs = pd.DataFrame({k: v for k, v in d["obs_cols"].items()}, index=idx)
    # 标签权威源 = S3 full-metadata.csv（v3 实测 quirk：官方 annotations h5ad 的
    # cell_ontology_class 存 louvain/leiden 簇号而非类型名——旧格式处理管线产物，记偏差）
    log(f"  in-file cell_ontology_class top5: "
        f"{dict(pd.Series(obs['cell_ontology_class'].astype(str).values).value_counts().head(5))}"
        if "cell_ontology_class" in obs.columns else "  in-file 无 cell_ontology_class")
    meta_cell_arr = meta["cell"].astype(str).values
    exact = {c: i for i, c in enumerate(meta_cell_arr)}
    # full-metadata 的 cell 列对 FACS 行为 NaN——'index' 列为备选权威 key
    meta_idx_arr = meta["index"].astype(str).values
    exact_i = {c: i for i, c in enumerate(meta_idx_arr)}
    exact_i_nodot = {c.split(".")[0]: i for i, c in enumerate(meta_idx_arr)}
    m_meth_i = meta[meta["method"].astype(str) == meth]
    log(f"  meta {meth} index[:5]: {m_meth_i['index'].astype(str).head(5).tolist()}")
    key_candidates = {}
    if "cell" in obs.columns:
        key_candidates["cell_col"] = obs["cell"].astype(str).values
    idx_arr = np.array([str(s) for s in idx])
    key_candidates["index"] = idx_arr
    key_candidates["index_nodot"] = np.array([k.split(".")[0] for k in idx_arr])
    # 诊断：meta 侧本方法本组织的 cell 样本（join 失败时人工比对格式）
    m_meth = meta[meta["method"].astype(str) == meth]
    m_meth_t = m_meth[m_meth["tissue"].astype(str).str.contains("Liver", case=False, na=False)]
    if len(m_meth_t):
        log(f"  meta {meth} Liver cell[:5]: {m_meth_t['cell'].astype(str).head(5).tolist()}")
    else:
        log(f"  meta {meth} cell[:5]: {m_meth['cell'].astype(str).head(5).tolist()}")
    # 变体匹配：obs key 与 meta cell 各自生成变体后互查
    def variants(s):
        s = str(s)
        v = [s]
        if "." in s:
            v.append(s.split(".")[0])
        if s.startswith("MACA_"):
            v.append(s[5:])
        return v
    meta_var = {}
    for i, c in enumerate(meta_cell_arr):
        for vv in variants(c):
            meta_var.setdefault(vv, i)
    best = None
    for nm, keys in key_candidates.items():
        rate = float(np.mean([k in exact for k in keys[:2000]]))
        rate_i = float(np.mean([k in exact_i for k in keys[:2000]]))
        rate_in = float(np.mean([k.split(".")[0] in exact_i_nodot for k in keys[:2000]]))
        vrate = float(np.mean([any(vv in meta_var for vv in variants(k))
                               for k in keys[:2000]]))
        log(f"  join candidate '{nm}': meta_cell={rate:.4f} meta_index={rate_i:.4f} "
            f"meta_index_nodot={rate_in:.4f} variant={vrate:.4f}")
        score = max(rate, rate_i, rate_in, vrate)
        if best is None or score > best[1]:
            best = (nm, score, keys)
    key_src, join_mode = best[2], best[0] + ":exact"
    rows = np.array([exact.get(k, exact_i.get(k,
                     exact_i_nodot.get(k.split(".")[0], -1))) for k in key_src])
    if (rows >= 0).mean() <= 0.9:
        pre = {}
        for i, c in enumerate(meta_idx_arr):
            pre.setdefault(c[:18], i)
        rows2 = np.array([pre.get(k[:18], -1) for k in key_src])
        if (rows2 >= 0).mean() > (rows >= 0).mean():
            rows, join_mode = rows2, best[0] + ":prefix18(meta_index)"
    match_rate = float((rows >= 0).mean())
    log(f"  meta join: mode={join_mode} match_rate={match_rate:.4f}")
    if match_rate > 0.9:
        sub = meta.iloc[rows[rows >= 0]]
        # 交叉核对：文件内 age/sex/mouse.id vs 权威元数据（旧格式 sanity，仅诊断）
        for c in ["age", "sex", "mouse.id"]:
            if c in obs.columns:
                invals = obs[c].astype(str).values[rows >= 0]
                metvals = sub[c].astype(str).values
                log(f"  cross-check {c}: agreement={np.mean(invals == metvals):.4f} | "
                    f"in-file[:3]={invals[:3].tolist()} meta[:3]={metvals[:3].tolist()}")
        for c in ["mouse.id", "age", "sex", "cell_ontology_class"]:
            obs[c] = ""
            obs.iloc[rows >= 0, obs.columns.get_loc(c)] = sub[c].astype(str).values
    else:
        log("  FATAL: 元数据 join 失败——打印双方 key 样本排查")
        log(f"  obs key[:3]: {key_src[:3].tolist()}")
        log(f"  meta cell[:3]: {meta_cell_arr[:3].tolist()}")
        sys.exit(1)

    # 肝 hepatocyte
    labels = obs["cell_ontology_class"].astype(str)
    hep_mask = (labels == "hepatocyte").values
    log(f"  cell types (top8): {labels.value_counts().head(8).to_dict()}")
    log(f"  hepatocyte cells: {int(hep_mask.sum())}/{n_cells}")
    obs_h = obs[hep_mask].copy()
    obs_h["age_m"] = obs_h["age"].astype(str).str.replace("m", "", regex=False).astype(int)

    # 基因集覆盖（大小写兜底映射）
    gi = {str(g): i for i, g in enumerate(d["var_names"])}
    def map_genes(genes):
        direct = [gi[g] for g in genes if g in gi]
        miss_g = [g for g in genes if g not in gi]
        up = {str(g).upper(): i for i, g in enumerate(d["var_names"])}
        recov = [up[g.upper()] for g in miss_g if g.upper() in up]
        return direct + recov, len(direct), len(recov)

    func_idx, nd, nr = map_genes(list(FUNCTIONAL_MARKERS))
    log(f"  func coverage: direct={nd} case-recovered={nr} / {len(FUNCTIONAL_MARKERS)}")
    ag_hi_idx, ndh, nrh = map_genes(list(AGING_HIGH))
    ag_lo_idx, ndl, nrl = map_genes(list(AGING_LOW))
    log(f"  aging coverage: hi={ndh}+{nrh}/{len(AGING_HIGH)} lo={ndl}+{nrl}/{len(AGING_LOW)}")

    # 伪批量：每动物 sum（X 原始计数假定——已由 sample values 核查，非整数则报警）
    X = d["X"]
    # 行索引对齐：X 行顺序 == obs 原始行序（obs index 顺序即 X 行序）
    obs_h["_row"] = np.where(hep_mask)[0]
    xs = sample_vals(X)
    if all(abs(v - round(v)) < 1e-3 for v in xs):
        log("  X 值核查：近似整数 → 按原始计数求和")
    else:
        log("  WARNING: X 非整数（可能已归一化）——伪批量 sum 语义存疑，结果降描述性")
    Xh_rows = []
    keep = []
    for aid_, g in obs_h.groupby("mouse.id"):
        if len(g) < 100:
            log(f"    animal {aid_} (age {g['age_m'].iloc[0]}m {g['sex'].iloc[0]}): "
                f"{len(g)} hepatocytes <100 → 剔除")
            continue
        keep.append({"animal": aid_, "age_m": int(g["age_m"].iloc[0]),
                     "sex": str(g["sex"].iloc[0]), "n_cells": len(g)})
        if hasattr(X, "indptr"):  # sparse
            Xh_rows.append(np.asarray(X[g["_row"].values].sum(axis=0)).ravel())
        else:
            Xh_rows.append(X[g["_row"].values].sum(axis=0))
    # 逐动物肝细胞数全表（含被剔除者）——组成/QC 证据
    obs_h.groupby("mouse.id").agg(
        n_hep=("n_counts", "size"), age=("age_m", "first"), sex=("sex", "first")
    ).reset_index().to_csv(f"{OUT}/liver_hep_per_animal_{meth}.csv", index=False)
    if not keep:
        log("  FATAL: 无 >=100 细胞动物")
        sys.exit(1)
    cnt = np.vstack(Xh_rows).T.astype(np.float64)  # genes × animals
    log(f"  pseudobulk: {cnt.shape[0]} genes × {cnt.shape[1]} animals")
    log(f"  pseudobulk value sample: {np.round(cnt[:3, 0], 2).tolist()}")

    # 评分：rank_score 接收基因【名】列表（集合匹配由函数内部完成）
    mat_log = norm_log(cnt)
    gene_names = [str(g) for g in d["var_names"]]
    func_names = [gene_names[i] for i in func_idx]
    ag_hi_names = [gene_names[i] for i in ag_hi_idx]
    ag_lo_names = [gene_names[i] for i in ag_lo_idx]
    s_func = rank_score(mat_log, gene_names, func_names, None)
    s_ag = rank_score(mat_log, gene_names, ag_hi_names, ag_lo_names)
    tbl = pd.DataFrame(keep)
    tbl["func_score"] = s_func
    tbl["aging_score"] = s_ag
    tbl["platform"] = meth
    results[meth] = tbl
    log("\n" + tbl.to_string(index=False))

results_tbl = pd.concat(results.values(), ignore_index=True)
results_tbl.to_csv(f"{OUT}/liver_scrna_pseudobulk_scores.csv", index=False)

# ---------------------------------------------------------------- 5. LOO vs δ_bio（冻结判据）
from scipy.stats import spearmanr  # noqa: E402

log("\n== 5. LOO noise vs delta_bio（冻结判据，max 口径）==")
loo_rows, verdict_rows, dir_rows = [], [], []
for meth, g in results_tbl.groupby("platform"):
    for col, tag in [("func_score", "func"), ("aging_score", "aging")]:
        ages = sorted(g["age_m"].unique())
        per_age = {}
        jacks = {}
        for a in ages:
            vals = g.loc[g["age_m"] == a, col].values
            if len(vals) >= 3:
                loo = [(np.sum(vals) - v) / (len(vals) - 1) for v in vals]
                jacks[a] = float(np.std(loo, ddof=1))
            per_age[a] = {"n": int(len(vals)), "mean": round(float(np.mean(vals)), 3)}
        span = (per_age[max(ages)]["mean"] - per_age[min(ages)]["mean"])
        d_bio = abs(span) * 0.10
        d_noise_max = max(jacks.values()) if jacks else np.nan
        d_noise_mean = float(np.mean(list(jacks.values()))) if jacks else np.nan
        computable = sorted(jacks.keys())
        verdict = ("inestimable_no_ages" if not jacks else
                   "pass_judgeable" if d_noise_max < d_bio else "fail_noisy")
        loo_rows.append({"platform": meth, "score": tag,
                         "ages_all": str(ages), "ages_loo_computable": str(computable),
                         "delta_noise_max": round(d_noise_max, 4) if jacks else "NA",
                         "delta_noise_mean": round(d_noise_mean, 4) if jacks else "NA",
                         "span_first_to_last": round(span, 4),
                         "delta_bio_10pct": round(d_bio, 4),
                         "noise_lt_bio": bool(jacks) and bool(d_noise_max < d_bio),
                         "verdict": verdict})
        if tag == "func":
            verdict_rows.append({"platform": meth, "func_verdict": verdict,
                                 "n_loo_ages": len(computable), "loo_ages": str(computable),
                                 "delta_noise_max": round(d_noise_max, 4) if jacks else "NA",
                                 "delta_bio": round(d_bio, 4)})
    for col, expect in [("func_score", "down"), ("aging_score", "up")]:
        rho, p = spearmanr(g["age_m"], g[col])
        dir_rows.append({"platform": meth, "score": col, "spearman_rho": round(rho, 3),
                         "p": f"{p:.2e}", "expected": expect,
                         "pass": bool((rho < 0) if expect == "down" else (rho > 0))})
    # 组成效应单列：每年龄性组成 + 肝细胞占比
    comp = g.groupby("age_m").agg(n_animals=("animal", "count"),
                                  sexes=("sex", lambda s: dict(s.value_counts())),
                                  n_cells_mean=("n_cells", "mean")).reset_index()
    comp.to_csv(f"{OUT}/liver_scrna_composition_{meth}.csv", index=False)
    log(f"\n{meth} composition:\n{comp.to_string(index=False)}")

loo_tbl = pd.DataFrame(loo_rows)
verdict_tbl = pd.DataFrame(verdict_rows)
dir_tbl = pd.DataFrame(dir_rows)
loo_tbl.to_csv(f"{OUT}/liver_scrna_loo_vs_deltabio.csv", index=False)
verdict_tbl.to_csv(f"{OUT}/liver_scrna_verdict.csv", index=False)
dir_tbl.to_csv(f"{OUT}/liver_scrna_direction_sanity.csv", index=False)
log("\n== LOO table ==\n" + loo_tbl.to_string(index=False))
log("\n== verdict ==\n" + verdict_tbl.to_string(index=False))
log("\n== direction ==\n" + dir_tbl.to_string(index=False))

with open(f"{OUT}/structure_report.txt", "w") as fh:
    fh.write("\n".join(LOG_LINES))
log("\nDONE")
