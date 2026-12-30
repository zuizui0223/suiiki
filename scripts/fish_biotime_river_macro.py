"""Candidate matched river-station outcomes; protocol/source independence not certified."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_matched_basin import C,F,I,finite
o=Path("bio_macro");o.mkdir(exist_ok=True)
p=pd.read_csv("bio_frame/candidate_pairs.csv")
s=pd.read_csv("bio_frame/station_basin_candidates.csv")
r=pd.read_csv("bio_network/station_snap.csv")
a=pd.read_csv("prior/richness_panel.csv")
p=p.merge(s.drop(columns=["study","lat","lon"]),on="series",validate="many_to_one").merge(r[["series","status","reach_id","distance_m"]],on="series",how="left",validate="many_to_one")
p=p[p.status.eq("MATCHED")&p.basin_in_richness_panel].copy()
p["gain_rate"]=p.gains/p.n0;p["loss_rate"]=p.losses/p.n0;p["reappearance_rate"]=p.reappearance_detected/p.reappearance_risk.where(p.reappearance_risk>0)
p.to_csv(o/"matched_candidate_pairs.csv",index=False)
summary={"scope":"Exploratory only, protocol and original-study overlap unreviewed. Basin exposures use full satellite archive; no prospective claim.","matched_pairs":len(p),"matched_sites":int(p.series.nunique()),"matched_studies":int(p.study.nunique()),"matched_basins":int(p.basin.nunique()),"regions":{},"fits":[]}
for name,g in [("all_candidate",p),("geo_unused_candidate",p[p.geo_unused_candidate])]:
    if g.empty:continue
    ylist=["jaccard","gain_rate","loss_rate","reappearance_rate"]
    # Each site equally weighted, then each study-basin equally weighted.
    v=g.groupby(["study","basin","series"])[ylist+["n0","year"]].mean().groupby(["study","basin"]).mean().reset_index()
    v=v.merge(a,on="basin",validate="many_to_one")
    summary["regions"][name]=v.groupby("region").basin.nunique().to_dict()
    for y in ylist:
        h=finite(v,[y]+C+F+["n0","year"]).copy()
        h=h[h.groupby("study").basin.transform("nunique").ge(3)].reset_index(drop=True)
        rec={"scope":name,"outcome":y,"n":len(h),"studies":int(h.study.nunique()),"basins":int(h.basin.nunique()),"blocks":int(h.block.nunique())}
        if len(h)<60 or h.block.nunique()<10 or h.study.nunique()<3:summary["fits"].append({**rec,"status":"INSUFFICIENT"});continue
        X=h[C+F+["n0","year"]];X=(X-X.mean())/X.std(ddof=0).replace(0,1)
        X=X.loc[:,X.std(ddof=0)>1e-12]
        if not set(F)<=set(X):summary["fits"].append({**rec,"status":"NO_VARIATION"});continue
        for k,(u,w) in zip(I,[(F[0],F[1]),(F[0],F[2]),(F[1],F[2])]):X[k]=X[u]*X[w]
        for k in F:X[k+"_sq"]=X[k]**2
        X=pd.concat([X,pd.get_dummies(h.study,prefix="study",drop_first=True,dtype=float)],axis=1)
        X=sm.add_constant(X)
        if len(h)<5*X.shape[1] or h[y].std(ddof=0)<1e-12 or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:summary["fits"].append({**rec,"status":"DESIGN","parameters":X.shape[1]});continue
        weights=1/h.groupby("basin").basin.transform("size")
        fit=sm.WLS((h[y]-h[y].mean())/h[y].std(ddof=0),X,weights=weights).fit(cov_type="cluster",cov_kwds={"groups":h.block,"df_correction":True},use_t=True)
        summary["fits"].append({**rec,"status":"FIT","terms":{k:{"beta":float(fit.params[k]),"ci95":fit.conf_int().loc[k].tolist(),"p":float(fit.pvalues[k])} for k in F+I}})
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("BIO_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
