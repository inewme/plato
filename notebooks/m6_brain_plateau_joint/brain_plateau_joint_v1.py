# Brain func plateau joint kernel v1 (prereg supplement 936eb2f)
# ENCODE4 cortex (PND4-2mo) + BrainAgingSpatialAtlas (1/6/21mo) + TMS droplet brain (1/3/18/21/24/30mo) [+PFC P84 cross-check]
import os, time, tarfile, shutil, gzip, subprocess, io
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
from scipy.io import mmread
from scipy import sparse

W="/kaggle/working"; T="/kaggle/tmp"
os.makedirs(f"{W}/out", exist_ok=True); os.makedirs(T, exist_ok=True)
LOG=open(f"{W}/out/kernel_log.txt","w")
def log(m):
    s=f"[{time.strftime('%H:%M:%S')}] {m}"; print(s); LOG.write(s+"\n"); LOG.flush()

PANEL={'Syn1','Snap25','Stx1a','Syt1','Dlg4','Homer1','Grin1','Grin2a','Gria1','Gria2','Camk2a','Bdnf','Slc17a7','Gad1','Gad2','Gabra1'}
X_M={"PND_04":0.133,"PND_10":0.333,"PND_14":0.467,"PND_25":0.833,"PND_36":1.2,"PNM_02":2.0}
ENC4_TPS=["PND_04","PND_10","PND_14","PND_25","PND_36","PNM_02"]

def norm_csc(mat):
    mat=mat.tocsc()
    sums=np.asarray(mat.sum(axis=0)).ravel(); sums=np.maximum(sums,1.0)
    per=np.repeat(1e4/sums,np.diff(mat.indptr))
    mat.data=np.log1p(mat.data*per).astype(np.float32)
    return mat

def score_csc_cols(mat, hi_rows):
    ip,dat,idx=mat.indptr,mat.data,mat.indices
    ncol=mat.shape[1]; out=np.full(ncol,np.nan,dtype=np.float32)
    hr=np.array(sorted(hi_rows)) if hi_rows else np.array([],dtype=int)
    for j in range(ncol):
        lo,hi_=ip[j],ip[j+1]; vals=dat[lo:hi_]; rows_=idx[lo:hi_]; ndet=len(vals)
        if ndet==0: continue
        order=np.argsort(vals,kind="stable")
        rr=np.empty(ndet,dtype=np.float32); rr[order]=np.arange(1,ndet+1,dtype=np.float32)
        if len(hr):
            mask=np.isin(rows_,hr)
            if mask.sum()>=5: out[j]=float(np.mean(rr[mask]))-(ndet+1)/2
    return out

_SRC_SC={}  # (src, x_months) -> np.array of per-cell scores (for bootstrap)

def score_h5ad_stream(fn, panel, agcol_pref=("age","age_group","development_stage","donor_age")):
    """streaming per-cell rank_score straight from H5AD sparse storage (no full matrix in memory)"""
    import h5py
    a=ad.read_h5ad(fn, backed="r")
    obs=a.obs; var=np.array([str(v) for v in a.var_names])
    agcol=[c for c in obs.columns if c.lower() in agcol_pref][0]
    ages=obs[agcol].astype(str).values
    hi_arr=np.array([i for i,g in enumerate(var) if g in panel],dtype=int)
    h=h5py.File(fn,"r"); g=h["X"]
    et=g.attrs.get("encoding-type","csr_matrix") if "X" in h else "csr_matrix"
    n_cells=a.n_obs; n_var=a.n_vars
    log(f"X encoding={et}; layout=({n_cells},{n_var})")
    if et=="array":
        scores=np.full(n_cells,np.nan,dtype=np.float32)
        CH=2000
        for lo0 in range(0,n_cells,CH):
            hi0=min(lo0+CH,n_cells)
            blk=np.asarray(g[lo0:hi0,:],dtype=np.float32)
            for r in range(blk.shape[0]):
                vals=blk[r]; nz=np.where(vals>0)[0]
                ndet=len(nz)
                if ndet==0: continue
                v2=vals[nz]; order=np.argsort(v2,kind="stable")
                rr=np.empty(ndet,dtype=np.float32); rr[order]=np.arange(1,ndet+1,dtype=np.float32)
                rows_=nz
                if len(hi_arr):
                    mask=np.isin(rows_,hi_arr)
                    if mask.sum()>=5: scores[lo0+r]=float(np.mean(rr[mask]))-(ndet+1)/2
        h.close(); return scores, ages, agcol
    if et=="csr_matrix" or n_cells<=n_var:
        if et=="csc_matrix": raise RuntimeError(f"unexpected csc with layout ({n_cells},{n_var})")
        data,indices,indptr=g["data"],g["indices"],g["indptr"]
        scores=np.full(n_cells,np.nan,dtype=np.float32)
        for i in range(n_cells):
            lo,hi_=int(indptr[i]),int(indptr[i+1]); vals=data[lo:hi_]; rows_=indices[lo:hi_]
            ndet=len(vals)
            if ndet==0: continue
            order=np.argsort(vals,kind="stable")
            rr=np.empty(ndet,dtype=np.float32); rr[order]=np.arange(1,ndet+1,dtype=np.float32)
            if len(hi_arr):
                mask=np.isin(rows_,hi_arr)
                if mask.sum()>=5: scores[i]=float(np.mean(rr[mask]))-(ndet+1)/2
    else:
        # CSC over cells axis: build per-cell from columns is costly -> stream genes accumulating
        data,indices,indptr=g["data"],g["indices"],g["indptr"]
        vals_list=[[] for _ in range(n_cells)]
        for j in range(n_var):
            lo,hi_=int(indptr[j]),int(indptr[j+1])
            cells_=indices[lo:hi_]; vv=data[lo:hi_]
            if len(vv)==0: continue
            for ci,vv_ in zip(cells_,vv): vals_list[ci].append((j,vv_))
        scores=np.full(n_cells,np.nan,dtype=np.float32)
        for i in range(n_cells):
            pairs=vals_list[i]; ndet=len(pairs)
            if ndet==0: continue
            vv=np.array([v for _,v in pairs]); order=np.argsort(vv,kind="stable")
            rr=np.empty(ndet,dtype=np.float32); rr[order]=np.arange(1,ndet+1,dtype=np.float32)
            rows_=np.array([j for j,_ in pairs],dtype=int)
            mask=np.isin(rows_,hi_arr)
            if mask.sum()>=5: scores[i]=float(np.mean(rr[mask]))-(ndet+1)/2
    h.close()
    return scores, ages, agcol

# ---------- 1. ENCODE4 cortex ----------
sub=subprocess.run(["curl","-sL","--ssl-no-revoke","-m","60",
  "https://raw.githubusercontent.com/erebboah/enc4_mouse_paper/main/snrna/ref/enc4_mouse_metadata_fixed.csv"],
  capture_output=True)
meta=pd.read_csv(io.BytesIO(sub.stdout))
df=meta[(meta.tissue=="Cortex")&(meta.technology=="Parse")].copy()
acc2rows={a:g for a,g in df.groupby("rna_file_accession")}
def fetch(acc):
    p=f"{T}/{acc}.tar.gz"
    try:
        r=requests.get(f"https://www.encodeproject.org/files/{acc}/?format=json",timeout=60)
        href=r.json()["href"]
        with requests.get(f"https://www.encodeproject.org{href}",stream=True,timeout=180) as resp:
            resp.raise_for_status()
            with open(p,"wb") as f:
                for ch in resp.iter_content(1<<20): f.write(ch)
        return acc,p
    except Exception: return acc,None
enc=[]
accs=df.rna_file_accession.unique().tolist()
log(f"ENC4 cortex: {len(accs)} Parse bundles")
paths={}
with ThreadPoolExecutor(6) as exx:
    for fut in as_completed({exx.submit(fetch,a):a for a in accs}):
        a,p=fut.result(); paths[a]=p
done=0
for acc in accs:
    p=paths.get(acc)
    if p is None: continue
    try:
        r0=acc2rows[acc].iloc[0]; ex=f"{T}/ex_{acc}"; os.makedirs(ex,exist_ok=True)
        with tarfile.open(p,"r:gz") as tf: tf.extractall(ex)
        inner=None
        for root,dirs,files in os.walk(ex):
            if any(f.endswith(".mtx") or f.endswith(".mtx.gz") for f in files): inner=root; break
        if inner is None: shutil.rmtree(ex); os.remove(p); continue
        mtx=[f for f in os.listdir(inner) if f.endswith(".mtx") or f.endswith(".mtx.gz")][0]
        mat=sparse.csc_matrix(mmread(os.path.join(inner,mtx)))
        feat=None
        for cand in ["features.tsv.gz","features.tsv","genes.tsv.gz","genes.tsv"]:
            fp=os.path.join(inner,cand)
            if os.path.exists(fp):
                op=gzip.open if cand.endswith(".gz") else open
                with op(fp,"rt") as fh: feat=[ln.rstrip("\n").split("\t")[1] for ln in fh]
                break
        if feat is None: shutil.rmtree(ex); os.remove(p); continue
        if mat.shape[0]!=len(feat): mat=mat.T.tocsc()
        mat=norm_csc(mat)
        hi={i for i,g in enumerate(feat) if g in PANEL}
        sc=score_csc_cols(mat,hi); sc=sc[~np.isnan(sc)]
        shutil.rmtree(ex); os.remove(p)
        if len(sc): enc.append({"tp":r0["timepoint"],"scores":sc})
    except Exception as e:
        log(f"ENC4 ERR {acc}: {type(e).__name__}")
        shutil.rmtree(f"{T}/ex_{acc}",ignore_errors=True)
    done+=1
    if done%40==0: log(f"  ENC4 {done}/{len(accs)}")
enc_tp=[]
for tp in ENC4_TPS:
    arrs=[e["scores"] for e in enc if e["tp"]==tp]
    if arrs:
        pool=np.concatenate(arrs)
        enc_tp.append({"x":X_M[tp],"y":float(np.mean(pool)),"n":int(len(pool)),"src":"ENCODE4_cortex"})
        _SRC_SC[("ENCODE4_cortex",X_M[tp])]=pool
log(f"ENC4 done: {len(enc)} bundles -> {len(enc_tp)} timepoints")

# ---------- 2. BrainAgingSpatialAtlas via cellxgene-census ----------
subprocess.run(["pip","install","-q","cellxgene-census"],timeout=900)
import anndata as ad
ba_pts=[]
ba_file=f"{T}/ba_source.h5ad"
try:
    import cellxgene_census as ccx
    with ccx.open_soma() as cens:
        cdf=cens["census_info"]["datasets"].read().concat().to_pandas()
        namecol=[c for c in cdf.columns if "title" in c.lower() or "name" in c.lower()][0]
        hit=cdf[cdf[namecol].str.contains("BrainAgingSpatialAtlas",case=False,na=False)]
        if not len(hit):
            hit=cdf[cdf[namecol].str.contains("aging",case=False,na=False) & cdf[namecol].str.contains("brain",case=False,na=False)]
            log(f"broadened brain-aging hits: {len(hit)} -> {hit[namecol].tolist()[:6]}")
        log(f"census hit: {len(hit)} -> {[h for h in hit[namecol].tolist()[:3]]}; cols={list(cdf.columns)}")
        if len(hit):
            ccx.download_source_h5ad(hit.iloc[0].dataset_id, to_path=ba_file)
except Exception as e:
    log(f"BA census FAILED: {type(e).__name__}: {str(e)[:200]}")
if os.path.exists(ba_file) and os.path.getsize(ba_file)>1e6:
    try:
        sc, ages, agcol = score_h5ad_stream(ba_file, PANEL)
        log(f"BA streamed: {len(sc)} cells; ages: {pd.Series(ages).value_counts().to_dict()}")
        import re
        def ba_age(v):
            m=re.search(r"(\d+)\s*(week|wk|month|mo|day|d)",str(v).lower())
            if not m: return np.nan
            n=int(m.group(1)); u=m.group(2)
            if u in ("week","wk"): return n/4.345
            if u in ("month","mo"): return float(n)
            if u in ("day","d"): return n/30.4
            return np.nan
        mm=np.array([ba_age(v) for v in ages])
        ok=~np.isnan(sc) & ~np.isnan(mm)
        sc2=sc[ok]; m2=mm[ok]
        for age in [1.0,6.0,21.0]:
            s=sc2[m2==age]
            if len(s)>=500:
                ba_pts.append({"x":age,"y":float(np.mean(s)),"n":int(len(s)),"src":"BrainAging_sn"})
                _SRC_SC[("BrainAging_sn",age)]=s
        log(f"BA scored cells: {len(sc2)}; age dist: {pd.Series(m2).value_counts().to_dict()}")
    except Exception as e:
        log(f"BA processing FAILED: {type(e).__name__}: {str(e)[:300]}")
else:
    log("BA source unavailable -> BA points skipped (honest note)")

# ---------- 3. TMS droplet brain ----------
tms_pts=[]
try:
    files=None
    for _att in range(4):
        try:
            r=requests.get("https://api.figshare.com/v2/articles/12654728",timeout=60)
            files=r.json()["files"]; break
        except Exception as _e:
            log(f"figshare attempt {_att}: {type(_e).__name__}"); time.sleep(8)
    if files is None: raise RuntimeError("figshare API unreachable after retries")
    log(f"figshare n_files={len(files)}; sample={[f['name'] for f in files[:15]]}")
    brain=[f for f in files if "rain" in f["name"].lower()]
    brain.sort(key=lambda f: (0 if "droplet" in f["name"].lower() else 1))
    log(f"TMS brain candidates: {[(f['name'],round(f['size']/1e6)) for f in brain]}")
    if brain:
        f=brain[0]; fn=f"{T}/tms_brain.h5ad"
        with requests.get(f"https://ndownloader.figshare.com/files/{f['id']}",stream=True,timeout=1800) as resp:
            resp.raise_for_status()
            with open(fn,"wb") as fh:
                for ch in resp.iter_content(1<<20): fh.write(ch)
        a=ad.read_h5ad(fn, backed="r")
        log(f"TMS brain loaded: {a.n_obs} cells; obs cols: {list(a.obs.columns)[:14]}")
        sc, ages, _ = score_h5ad_stream(fn, PANEL)
        def tms_age(v):
            v=str(v).lower()
            for m in [30,24,21,18,6,3,1]:
                if str(m) in v: return float(m)
            return np.nan
        mm=np.array([tms_age(v) for v in ages])
        ok=~np.isnan(sc) & ~np.isnan(mm)
        sc=sc[ok]; mm=mm[ok]
        log(f"TMS scored: {len(sc)} cells; ages: {pd.Series(mm).value_counts().to_dict()}")
        for age in [1.0,3.0,18.0,21.0,24.0,30.0]:
            s=sc[mm==age]
            if len(s)>=100:
                tms_pts.append({"x":age,"y":float(np.mean(s)),"n":int(len(s)),"src":"TMS_facs_brain"})
                _SRC_SC[("TMS_facs_brain",age)]=s
except Exception as e:
    log(f"TMS FAILED: {type(e).__name__}: {str(e)[:300]}")

# ---------- 4. PFC GSE298260 cross-check (optional) ----------
pfc_val=None
try:
    r=requests.get("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298260/suppl/",timeout=60)
    names=[ln.split('href="')[1].split('"')[0] for ln in r.text.split("\n") if 'href="' in ln and "Parent" not in ln]
    log(f"GSE298260 suppl: {names[:12]}")
    proc=[n for n in names if (".h5ad" in n or ".h5" in n or "count" in n.lower())]
    if proc:
        fn=f"{T}/pfc_{proc[0]}"
        with requests.get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298260/suppl/{proc[0]}",stream=True,timeout=1800) as resp:
            with open(fn,"wb") as fh:
                for ch in resp.iter_content(1<<20): fh.write(ch)
        log(f"PFC downloaded {proc[0]} ({os.path.getsize(fn)/1e6:.0f}MB)")
        a=ad.read_h5ad(fn)
        log(f"PFC loaded {a.n_obs}; cols {list(a.obs.columns)[:10]}")
        X=sparse.csc_matrix(a.X) if not sparse.issparse(a.X) else a.X.tocsc(); X=X.T.tocsc()
        feat=[str(g) for g in a.var_names]; hi={i for i,g in enumerate(feat) if g in PANEL}
        X=norm_csc(X); sc=score_csc_cols(X,hi); ok=~np.isnan(sc)
        agcol=[c for c in a.obs.columns if c.lower() in ("age","timepoint","age_group","condition","group")]
        if agcol:
            vals=a.obs[agcol[0]].astype(str).values[ok]
            adult=np.array([("84" in v) or ("adult" in v.lower()) or ("p84" in v.lower()) for v in vals],bool)
            s=sc[ok] if not adult.any() else sc[ok][adult]
            if len(s)>=300: pfc_val=float(np.mean(s)); log(f"PFC adult func mean: {pfc_val:.0f}")
    else:
        log("PFC: no processed file -> cross-check skipped (honest)")
except Exception as e:
    log(f"PFC FAILED: {type(e).__name__}: {str(e)[:200]}")

# ---------- 5. joint fit + bootstrap ----------
pts=enc_tp+ba_pts+tms_pts
pts=sorted(pts,key=lambda p:p["x"])
pd.DataFrame(pts).to_csv(f"{W}/out/joint_curve.csv",index=False)
xs=np.array([p["x"] for p in pts]); ys=np.array([p["y"] for p in pts])
log("joint: "+"; ".join(f"{p['src']}@{p['x']}={p['y']:.0f}" for p in pts))
def fit_linear(x,y):
    A=np.vstack([np.ones_like(x),x]).T; b=np.linalg.lstsq(A,y,rcond=None)[0]; return b,A@b
def fit_plateau(x,y,c):
    A=np.vstack([np.ones_like(x),np.minimum(x,c)]).T; b=np.linalg.lstsq(A,y,rcond=None)[0]; return b,A@b
def bic(y,pred,k):
    n=len(y); ssr=float(np.sum((y-pred)**2)); return n*np.log(max(ssr,1e-12)/n)+k*np.log(n)
b1,p1=fit_linear(xs,ys)
best=(np.inf,None)
for c in xs[1:-1]:
    b2,p2=fit_plateau(xs,ys,c); b_=bic(ys,p2,3)
    if b_<best[0]: best=(b_,c)
dbic=best[0]-bic(ys,p1,2)
log(f"point fit: dbic={dbic:.2f} break={best[1]} supported={dbic<=-6}")
rng=np.random.default_rng(20261213)
B=500; boots=[]
for bi in range(B):
    ys2=[]
    for p in pts:
        s=_SRC_SC[(p["src"],p["x"])]
        ys2.append(float(np.mean(rng.choice(s,size=min(len(s),5000),replace=True))))
    xs2=np.array([p["x"] for p in pts]); y2=np.array(ys2)
    b1,p1=fit_linear(xs2,y2); bb=(np.inf,None)
    for c in xs2[1:-1]:
        b2,p2=fit_plateau(xs2,y2,c); b_=bic(y2,p2,3)
        if b_<bb[0]: bb=(b_,c)
    boots.append({"dbic":bb[0]-bic(y2,p1,2),"brk":bb[1]})
    if bi%100==0: log(f"  boot {bi}/{B}")
boot=pd.DataFrame(boots)
ci={"dbic_point":round(dbic,2),"plateau_supported_point":bool(dbic<=-6),
    "dbic_boot_median":round(boot.dbic.median(),2),"dbic_le_minus6_frac":round(float((boot.dbic<=-6).mean()),2),
    "break_ci_lo":float(boot["brk"].quantile(0.025)),"break_ci_hi":float(boot["brk"].quantile(0.975))}
pd.DataFrame([ci]).to_csv(f"{W}/out/plateau_ci.csv",index=False)
cv={"pfc_p84_func_mean":pfc_val,"enc4_2mo_func_mean":next((p["y"] for p in pts if p["src"]=="ENCODE4_cortex" and p["x"]==2.0),None)}
pd.DataFrame([cv]).to_csv(f"{W}/out/cross_validation.csv",index=False)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(9,5))
srcs={}
for p in pts: srcs.setdefault(p["src"],[]).append((p["x"],p["y"]))
for s,v in srcs.items():
    v=sorted(v); ax.plot([a for a,_ in v],[b for _,b in v],marker="o",label=s)
ax.set_xscale("log"); ax.set_xlabel("age (months, log)"); ax.set_ylabel("brain func rank_score")
ax.set_title("Joint brain maturity curve (descriptive; multi-source cross-cohort)")
ax.legend(); fig.tight_layout(); fig.savefig(f"{W}/out/figure.png",dpi=150)
log("ALL DONE"); LOG.close()
