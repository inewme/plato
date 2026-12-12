# 健康度评分 kernel（预注册 a94fe8d/a1b1062 冻结判据，先 commit 后跑）
# health = func − λ·inflammation；λ=1 主设定 + {0.5, 2} 敏感性；管线与 M2/M3 逐字一致
# 产出：逐样本 func/infl/health + 17 器官判定（冻结 ΔBIC 判据，CI-only）
import importlib.util
import gzip
import os
import sys
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import linregress

_ASSET = "/kaggle/input/notebooks/williamhlq/plato-plateau-assets/__script__.py"
_spec = importlib.util.spec_from_file_location("plato_assets", _ASSET)
PA = importlib.util.module_from_spec(_spec)
sys.modules["plato_assets"] = PA
_spec.loader.exec_module(PA)

INFL_SET = ["Il6", "Il1a", "Il1b", "Tnf", "Ccl2", "Ccl5", "Ccl7", "Ccl8", "Ccl11",
            "Cxcl1", "Cxcl2", "Cxcl5", "Cxcl10", "Mmp3", "Mmp9", "Mmp12", "Mmp13",
            "Serpine1", "Timp1", "Igfbp3", "Igfbp4", "Mif", "Ptgs2", "Nlrp3"]

GEO_SUPP = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
            "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz")
GEO_META = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/"
            "GSE132040_MACA_Bulk_metadata.csv.gz")
os.makedirs("/tmp/geo", exist_ok=True)
for url, dst in [(GEO_SUPP, "/tmp/geo/counts.csv.gz"), (GEO_META, "/tmp/geo/meta.csv.gz")]:
    if not os.path.exists(dst):
        urllib.request.urlretrieve(url, dst)
    print(dst, os.path.getsize(dst), "bytes", flush=True)

meta = pd.read_csv("/tmp/geo/meta.csv.gz")
meta["organ"] = meta["source name"].astype(str).str.split("_").str[0].str.lower()
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
meta["sex"] = meta["characteristics: sex"].astype(str).str[0].str.upper()
print("samples:", len(meta), "organs:", sorted(meta.organ.unique()), flush=True)

with gzip.open("/tmp/geo/counts.csv.gz", "rt") as f:
    header = f.readline().rstrip("\n")
cols = header.split(",")
meta["hdr"] = meta["Sample name"].astype(str).map(
    lambda s: next((c for c in cols if c == s or c.startswith(s + ".")), None))
assert meta["hdr"].notna().all(), "unmatched columns"
cnt = pd.read_csv("/tmp/geo/counts.csv.gz", index_col=cols[0])
cnt = cnt[meta["hdr"].tolist()]
print("counts:", cnt.shape, flush=True)

genes = set(map(str, cnt.index))
overlap = sorted(set(INFL_SET) & genes & set(PA.FUNCTIONAL_MARKERS))
print(f"func/infl geneset overlap: {len(overlap)} {overlap}", flush=True)
func_gs = [g for g in PA.FUNCTIONAL_MARKERS if g in genes]
infl_gs = [g for g in INFL_SET if g in genes]
print(f"coverage: func {len(func_gs)}/{len(PA.FUNCTIONAL_MARKERS)}, "
      f"infl {len(infl_gs)}/{len(INFL_SET)}", flush=True)

mat_log = PA.norm_log(cnt.values.astype(np.float64))
S_func = PA.rank_score(mat_log, list(map(str, cnt.index)), func_gs)
S_infl = PA.rank_score(mat_log, list(map(str, cnt.index)), infl_gs)
del cnt, mat_log
res = meta[["Sample name", "organ", "age", "sex"]].copy()
res["func"] = S_func
res["infl"] = S_infl
for lam in (1.0, 0.5, 2.0):
    res[f"health_l{lam}"] = res["func"] - lam * res["infl"]

rows = []
for lam in (1.0, 0.5, 2.0):
    col = f"health_l{lam}"
    for organ, g in res.groupby("organ"):
        g = g.dropna(subset=["age", col]).sort_values("age")
        if len(g) < 4 or g.age.nunique() < 3:
            print(f"  skip {organ} l={lam}: n={len(g)}, ages={g.age.nunique()}", flush=True)
            continue
        x, y = g.age.values.astype(float), g[col].values.astype(float)
        lr = linregress(x, y)
        try:
            lin = PA.fit_flat_linear(x, y)
            f1 = PA.fit_segmented(x, y, n_breaks=1)
            f2 = PA.fit_segmented(x, y, n_breaks=2)
            d1 = lin.bic - f1.bic if f1.ok else np.nan
            d2 = lin.bic - f2.bic if f2.ok else np.nan
        except Exception as e:
            print(f"  verdict fail {organ} l={lam}: {e}", flush=True)
            d1 = d2 = np.nan
        s_func = linregress(x, g["func"].values.astype(float)).slope
        s_infl = linregress(x, g["infl"].values.astype(float)).slope
        share_infl = (-lam * s_infl) / (lr.slope - lam * s_infl) if abs(lr.slope - lam * s_infl) > 1e-9 else np.nan
        rows.append({"lambda": lam, "organ": organ, "n": len(g),
                     "slope_per_mo": lr.slope, "slope_p": lr.pvalue,
                     "dBIC_1brk": d1, "dBIC_2brk": d2,
                     "slope_func": s_func, "slope_infl": s_infl,
                     "infl_share_of_decline": share_infl})
vd = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(vd[vd["lambda"] == 1.0].to_string(index=False), flush=True)
res.to_csv("/kaggle/working/health_score_per_sample.csv", index=False)
vd.to_csv("/kaggle/working/health_verdicts.csv", index=False)
print("DONE", flush=True)
