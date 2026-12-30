"""Same-support factorial audit of water baseline richness and compact network features."""
from pathlib import Path
import json
import pandas as pd,numpy as np
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
o=Path("baseline_audit");o.mkdir(exist_ok=True)
d=pd.read_csv("graph_mechanism/paired.csv",dtype={"series":str})
old=["log_n0","year","season_2","season_3","season_4","wet_fraction_0","known_fraction_0","coverage_delta","water_absdelta"]
graph=["actual_reach_final_lower_0","reach_uncertainty_0","abs_reach_change_lower","abs_reach_change_upper"]
d["reach_uncertainty_0"]=d.actual_reach_final_upper_0-d.actual_reach_final_lower_0
d["abs_reach_change_lower"]=d.delta_actual_reach_final_lower.abs();d["abs_reach_change_upper"]=d.delta_actual_reach_final_upper.abs()
richer=["nodes_0"]+[k+s for k in ["wetmean","wetrange","wettrend","known","knownmin","switch","joint_known"] for s in ["_0"]]+["absdelta_"+k for k in ["wetmean","wetrange","wettrend","known","knownmin","switch","joint_known"]]
enriched=list(dict.fromkeys(old+richer))
models={"old_water":old,"old_graph":old+graph,"rich_water":enriched,"rich_graph":enriched+graph}
cols=list(dict.fromkeys(c for cs in models.values() for c in cs));z=d.dropna(subset=cols+["jaccard","river_block","source","region"]).copy();z=z[np.isfinite(z[cols+["jaccard"]]).all(axis=1)].sort_values(["series","year","quarter"]).reset_index(drop=True)
y=z.jaccard.to_numpy()
def fit_predict(tr,te,block,tune):
    p={}
    for m,cs in models.items():
        X=z[cs];g=z.iloc[tr][block].astype(str).reset_index(drop=True)
        alpha=10.
        if tune and g.nunique()>=3:
            splits=list(GroupKFold(min(5,g.nunique())).split(X.iloc[tr],y[tr],g))
            scores=[]
            for a in [1.,10.,100.,1000.]:
                err=np.full(len(tr),np.nan)
                for it,ie in splits:
                    f=make_pipeline(StandardScaler(),Ridge(alpha=a)).fit(X.iloc[tr[it]],y[tr[it]])
                    err[ie]=(f.predict(X.iloc[tr[ie]])-y[tr[ie]])**2
                scores.append((pd.Series(err).groupby(g).mean().mean(),a))
            alpha=min(scores)[1]
        p[m]=make_pipeline(StandardScaler(),Ridge(alpha=alpha)).fit(X.iloc[tr],y[tr]).predict(X.iloc[te])
    return p
pairs=[("old_graph","old_water"),("rich_water","old_water"),("rich_graph","rich_water"),("rich_graph","old_graph")]
res=[]
def score(ix,p,split,region,block,tune):
    q=z.iloc[ix][block].astype(str).reset_index(drop=True);e=pd.DataFrame({m:(y[ix]-v)**2 for m,v in p.items()});by=e.groupby(q).mean()
    for m,b in pairs:
        diff=by[b]-by[m];ci=np.quantile(np.random.default_rng(791).choice(diff.to_numpy(),size=(2000,len(diff)),replace=True).mean(1),[.025,.975]).tolist() if len(diff)>=10 else [None,None]
        res.append({"split":split,"region":region,"tuned":tune,"n":len(ix),"blocks":len(diff),"candidate":m,"reference":b,"gain":float(diff.mean()),"ci95":ci,"rmse":float(np.sqrt(e[m].mean())),"reference_rmse":float(np.sqrt(e[b].mean()))})
for tune in [False,True]:
    for block in ["river_block","source"]:
        if z[block].nunique()<5:continue
        p={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z[block]):
            v=fit_predict(tr,te,block,tune)
            for m in p:p[m][te]=v[m]
        score(np.arange(len(z)),p,block,"ALL",block,tune)
        for region in sorted(z.region.unique()):
            ix=np.flatnonzero(z.region.eq(region));score(ix,{m:v[ix] for m,v in p.items()},block,region,block,tune)
    for region in sorted(z.region.unique()):
        test=z.region.eq(region);train=~test & ~z.river_block.isin(z.loc[test,"river_block"]) & ~z.source.isin(z.loc[test,"source"])
        tr=np.flatnonzero(train);te=np.flatnonzero(test)
        if len(tr)<100 or len(te)<20:continue
        score(te,fit_predict(tr,te,"river_block",tune),"realm",region,"river_block",tune)
(o/"summary.json").write_text(json.dumps({"n":len(z),"results":res},indent=2,allow_nan=False))
print("BASELINE_AUDIT "+json.dumps([x for x in res if (x["region"]=="ALL" and x["split"]=="river_block") or (x["region"] in ["Palearctic","Nearctic"] and x["split"]=="realm")],allow_nan=False),flush=True)
