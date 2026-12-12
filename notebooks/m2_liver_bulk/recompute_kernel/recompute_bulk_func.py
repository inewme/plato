# 独立重算 GSE132040 肝 bulk func 轨迹（回应"bulk func 大降重新计算一下"）
# 本机 NCBI 下载被 TLS 吊销检查拦截（CRYPT_E_REVOCATION_OFFLINE）→ 按 axis2/本工程既有通路转 Kaggle kernel
# 管线与 M2 冻结口径逐字一致：CP10K+log1p（norm_log）→ singscore 型 rank_score（42/44 func 基因集）
# 产出：①与存档逐样本对照（验证存档）；②逐年龄均分与趋势统计；③分段回归 ΔBIC（1 段/2 段 vs 线性）
# 不预写结论——数据说什么是什么。
import importlib.util
import gzip
import os
import sys
import urllib.request

import numpy as np
import pandas as pd

_ASSET_PATH = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET_PATH)
PA = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = PA
_spec.loader.exec_module(PA)

OUT = "/kaggle/working"
GEO_SUPP = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
            "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz")
GEO_META = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
            "GSE132040_MACA_Bulk_metadata.csv.gz")
os.makedirs("/tmp/geo", exist_ok=True)
counts_path, meta_path = "/tmp/geo/counts.csv.gz", "/tmp/geo/meta.csv.gz"
for url, dst in [(GEO_SUPP, counts_path), (GEO_META, meta_path)]:
    if not os.path.exists(dst):
        urllib.request.urlretrieve(url, dst)
    print(dst, os.path.getsize(dst), "bytes", flush=True)

meta = pd.read_csv(meta_path)
meta = meta[meta["source name"].astype(str).str.startswith("Liver")].copy()
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
meta["sex"] = meta["characteristics: sex"].astype(str).str[0].str.upper()
print("liver samples in metadata:", len(meta),
      meta.groupby("sex").size().to_dict(), flush=True)

with gzip.open(counts_path, "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
meta["hdr"] = meta["Sample name"].astype(str).map(
    lambda s: next((c for c in cols if c == s or c.startswith(s + ".")), None))
assert meta["hdr"].notna().all(), "unmatched columns"
print("loading full counts matrix...", flush=True)
cnt = pd.read_csv(counts_path, index_col=cols[0])
cnt = cnt[meta["hdr"].tolist()]
print("counts:", cnt.shape, flush=True)

func_gs = [g for g in PA.FUNCTIONAL_MARKERS if g in set(map(str, cnt.index))]
print(f"func geneset coverage: {len(func_gs)}/{len(PA.FUNCTIONAL_MARKERS)}", flush=True)

mat_log = PA.norm_log(cnt.values.astype(np.float64))
S_func = PA.rank_score(mat_log, list(map(str, cnt.index)), func_gs)
res = meta[["Sample name", "age", "sex"]].copy()
res["func_score_recomputed"] = S_func
del cnt, mat_log

# ① 与存档逐样本对照（存档随 M2 kernel 拉回，文件在 dataset；此处用 kernel output 附带——改为 kernel 内自带存档值）
# 存档对照在本地完成（recompute 产物 vs 本地存档 CSV），kernel 只产出重算值。
print("\n[1] per-age func means (male):", flush=True)
m = res[res.sex == "M"].groupby("age")["func_score_recomputed"].agg(["mean", "count"])
print(m.to_string(), flush=True)

from scipy.stats import linregress, spearmanr  # noqa: E402

for sex, g in res.groupby("sex"):
    rho, p = spearmanr(g.age, g.func_score_recomputed)
    lr = linregress(g.age, g.func_score_recomputed)
    means = g.groupby("age")["func_score_recomputed"].mean()
    span_net = means.iloc[-1] - means.iloc[0]
    span_range = means.max() - means.min()
    print(f"\n[{sex}] Spearman rho={rho:.3f} (p={p:.3g}); linear slope={lr.slope:.2f}/mo "
          f"(p={lr.pvalue:.3g}); net span(first->last mean)={span_net:.1f}; "
          f"full range of age means={span_range:.1f}", flush=True)

print("\n[2] segmented regression (frozen criteria):", flush=True)
for sex in ("M", "F"):
    g = res[res.sex == sex].sort_values("age")
    x, y = g.age.values.astype(float), g.func_score_recomputed.values.astype(float)
    lin = PA.fit_flat_linear(x, y)
    f1 = PA.fit_segmented(x, y, n_breaks=1)
    f2 = PA.fit_segmented(x, y, n_breaks=2)
    d1 = lin.bic - f1.bic if f1.ok else float("nan")
    d2 = lin.bic - f2.bic if f2.ok else float("nan")
    print(f"  {sex}: dBIC_1brk={d1:.1f} dBIC_2brk={d2:.1f} "
          f"(both <6 => linear/monotonic, no breakpoint support)", flush=True)

res.to_csv(f"{OUT}/bulk_func_recomputed_per_sample.csv", index=False)
print("DONE", flush=True)
