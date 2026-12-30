"""Post-result common-support audit; no new hypothesis or outcome selection."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_matched_basin import C,F,I,finite,matrix
o=Path("support_audit");o.mkdir(exist_ok=True)
y="log_native_species"
z=finite(pd.read_csv("prior/richness_panel.csv"),[y]+C+F).reset_index(drop=True)
assert len(z)==2214 and z.block.nunique()==204
q=z.persistence.quantile([.25,.75]);z["stratum"]=np.select([z.persistence.le(q.iloc[0]),z.persistence.ge(q.iloc[1])],["low","high"],default="middle")
out=[]
for scope,a in [("global",z)]+list(z.groupby("region")):
    g=a[a.stratum.isin(["low","high"])].copy()
    rec={"scope":scope,"pre_n":len(g),"pre_strata":g.stratum.value_counts().to_dict()}
    if g.stratum.nunique()!=2:out.append({**rec,"status":"NO_STRATA"});continue
    bounds={}
    for k in ["amount","isolation"]:
        r=g.groupby("stratum")[k].quantile([.1,.9]).unstack()
        lo=float(r[.1].max());hi=float(r[.9].min());bounds[k]=[lo,hi]
    g=g[np.logical_and.reduce([g[k].between(*v) for k,v in bounds.items()])].copy()
    rec.update(bounds=bounds,n=len(g),blocks=int(g.block.nunique()),strata=g.stratum.value_counts().to_dict())
    for group in ["region","block_region"]:
        h=g.copy()
        if group=="block_region":
            h=h[h.groupby(group).stratum.transform("nunique").eq(2)&h.groupby(group).stratum.transform("size").ge(4)].copy()
        r0={**rec,"group":group,"n_fit":len(h),"blocks_fit":int(h.block.nunique()),"strata_fit":h.stratum.value_counts().to_dict()}
        if len(h)<60 or h.block.nunique()<10 or h.stratum.nunique()!=2:out.append({**r0,"status":"INSUFFICIENT"});continue
        h=h.reset_index(drop=True);X=matrix(h,C,F+I,group)
        for k in F:
            v=(h[k]-h[k].mean())/h[k].std(ddof=0);X[k+"_sq"]=v*v
        if len(h)<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:out.append({**r0,"status":"DESIGN","parameters":X.shape[1]});continue
        fit=sm.OLS((h[y]-h[y].mean())/h[y].std(ddof=0),X).fit(cov_type="cluster",cov_kwds={"groups":h.block,"df_correction":True},use_t=True)
        k="persistence_x_isolation";out.append({**r0,"status":"FIT","beta":float(fit.params[k]),"ci95":fit.conf_int().loc[k].tolist(),"p":float(fit.pvalues[k])})
(o/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("BIO_COMMON_SUPPORT "+json.dumps(out,allow_nan=False),flush=True)
