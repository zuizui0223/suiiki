"""Continuous observed water on actual sampled refuge routes; strict 100% is only sensitivity."""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_habitat_amount import C,Y,safe
from fish_mosaic_eval import evaluate
o=Path("route_results");o.mkdir(exist_ok=True)
p=pd.read_csv("route_frame/points.csv");m=pd.read_csv("route_frame/members.csv");r=pd.read_csv("route_frame/paths.csv");ends=pd.read_csv("route_frame/endpoints.csv")
shards=list(Path("route_shards").glob("**/ledger.json"));assert len(shards)==24,len(shards)
ledger=[v for f in shards for v in json.loads(f.read_text())];pd.DataFrame(ledger).to_csv(o/"ledger.csv",index=False)
months=[f"{y}_{i:02}" for y in [2022,2023,2024] for i in range(1,13)]
assert len(ledger)==p.tile.nunique()*36
assert not pd.DataFrame(ledger).duplicated(["tile","month"]).any()
fs=list(Path("route_shards").glob("**/*.csv"));a=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
assert not a.duplicated(["basin","node","month"]).any()
a=a.merge(p[["basin","node","reach_id"]],on=["basin","node"],validate="many_to_one")
# Local wet detection is a 3x3 window, not a requirement that every pixel be water.
a["w"]=np.where(a.wet.gt(0),1.,np.where(a.valid.ge(np.ceil(a.total*.5)),0.,np.nan))
a["n"]=a.w.notna().astype(int);a["wet_known"]=a.w.fillna(0)
b=a.groupby(["basin","reach_id","month"],as_index=False)[["n","wet_known"]].sum()
n=p.groupby(["basin","reach_id"]).size().rename("planned").reset_index()
b=b.merge(n,on=["basin","reach_id"],validate="many_to_one")
b["fraction"]=b.wet_known/b.n.where(b.n>0);b["coverage"]=b.n/b.planned
# All sampled reaches weighted by length. Missing is not a dry reach.
b=b.merge(m,on=["basin","reach_id"],validate="many_to_many")
b["weight"]=b.length.clip(lower=.03);b["obs_weight"]=b.weight*b.coverage;b["wet_weight"]=b.weight*b.wet_known/b.planned
b["fullwet"]=((b.coverage==1)&(b.fraction==1)).astype(int)
den=m.assign(weight=m.length.clip(lower=.03)).groupby("path").weight.sum()
s=b.groupby(["path","month"]).agg(known=("obs_weight","sum"),wet=("wet_weight","sum"),strict=("fullwet","sum")).reset_index()
s=s.merge(den.rename("den"),on="path").merge(r[["path","n_reach"]],on="path",validate="many_to_one")
s["cover"]=s.known/s.den;s["fraction"]=s.wet/s.known.where(s.known>0)
s["strict_open"]=(s.strict==s.n_reach).astype(float).where(s.cover>=.999999)
s=s.merge(ends,on=["path","month"],validate="one_to_one")
s.to_csv(o/"route_months.csv",index=False)
def stats(g):
    x=g.set_index("month").reindex(months);w=x.fraction.where(x.cover>=.5)
    if w.notna().sum()<12:return pd.Series(dtype=float)
    v=w.to_numpy();adj=np.isfinite(v[:-1])&np.isfinite(v[1:])
    co=x.dynamic_wet.eq(1)&x.stable_wet.eq(1)&w.notna()
    both=x.dynamic_wet.notna()&x.stable_wet.notna()
    record={"path_wet_fraction":w.mean(),"path_temporal_sd":w.std(ddof=0),"path_fragmented":(w.dropna()<.8).mean(),"path_severe_fragmented":(w.dropna()<.5).mean(),"path_reconnection":float(np.mean((v[:-1][adj]<.8)&(v[1:][adj]>=.8))) if adj.sum()>=6 else np.nan,"path_observed_share":float(w.notna().mean()),"endpoint_co_wet":float((x.dynamic_wet.eq(1)&x.stable_wet.eq(1))[both].mean()) if both.sum()>=6 else np.nan,"conditional_path_wet":w[co].mean() if co.sum()>=3 else np.nan,"strict_open":x.strict_open.mean(),"strict_months":int(x.strict_open.notna().sum())}
    return pd.Series(record)
records=[]
for pid,g in s.groupby("path"):
    v=stats(g)
    if len(v):records.append({"path":pid,**v.to_dict()})
assert records,"No qualified route chronology"
k=pd.DataFrame(records).merge(r,on="path",validate="one_to_one")
k.to_csv(o/"route_metrics.csv",index=False)
metrics=["path_wet_fraction","path_temporal_sd","path_fragmented","path_severe_fragmented","path_reconnection","path_observed_share","endpoint_co_wet","conditional_path_wet","strict_open","strict_months","distance"]
h=k.groupby(["cohort","basin"])[metrics].mean().reset_index()
h=h.merge(k.groupby(["cohort","basin"]).size().rename("routes").reset_index(),on=["cohort","basin"],validate="one_to_one")
support=r.groupby(["cohort","basin"]).agg(static_path_access=("reachable_draws","max"),dynamic_draws=("dynamic_draws","max")).reset_index()
support["static_path_access"]=support.static_path_access/support.dynamic_draws
h=h.merge(support[["cohort","basin","static_path_access"]],on=["cohort","basin"],validate="one_to_one")
h.to_csv(o/"basin_route_metrics.csv",index=False)
def panel(cohort):
    z=pd.read_csv("spell_input/"+cohort+"_spell_panel.csv")
    for j in [2,3,6]:z=z[(z[f"dry{j}_n"]>=12)&(z[f"wet{j}_n"]>=12)&(z[f"dry{j}_draws"]>=3)&(z[f"wet{j}_draws"]>=3)]
    z=z.merge(h[h.cohort.eq(cohort)].drop(columns="cohort"),on="basin",how="left",validate="one_to_one")
    z["low_precip"]=-np.log1p(z.bio12);z["log_routes"]=np.log1p(z.routes);return z
z,e=panel("full"),panel("early");assert len(z)==541 and len(e)==365
z.to_csv(o/"full_route.csv",index=False);e.to_csv(o/"early_route.csv",index=False)
print("ROUTE_SUPPORT "+json.dumps(safe({"files":len(ledger),"status":pd.DataFrame(ledger).status.value_counts().to_dict(),"full":int(z.path_wet_fraction.notna().sum()),"early":int(e.path_wet_fraction.notna().sum()),"regions":z[z.path_wet_fraction.notna()].region.value_counts().to_dict(),"quantiles":z[metrics].quantile([0,.25,.5,.75,1]).to_dict()})),flush=True)
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","path_observed_share","distance","static_path_access","log_routes"]
X=["straight_far20","graph_far20","dry6","wet3","recurrence","continuity"]
# Main estimation: amount-adjusted effects first; full adjustment separates unique pathway variation.
# Avoid forcing jointly collinear variants into the model. Report nominal CI, Holm in full evaluator.
for name,T in [("continuity",["path_wet_fraction","path_reconnection"]),("fragmentation",["path_fragmented","path_temporal_sd"]),("severe",["path_severe_fragmented"])]:
    out=o/name;out.mkdir(exist_ok=True)
    for label,base in [("amount",B),("full",B+X)]:
        records=[]
        for realm,g in [("global",z)]+list(z.groupby("region")):
            g=g.dropna(subset=base+T+[Y]).copy()
            if len(g)<max(25,len(base+T)+5) or g.block.nunique()<5:continue
            v=g[base+T];v=(v-v.mean())/v.std(ddof=0).replace(0,1);v=v.loc[:,v.std()>1e-9]
            if realm=="global":v=pd.concat([v,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
            v=sm.add_constant(v,has_constant="add")
            if np.linalg.matrix_rank(v)!=v.shape[1]:continue
            f=sm.OLS((g[Y]-g[Y].mean())/g[Y].std(ddof=0),v).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
            for t in T:
                if t in f.params:records.append(dict(region=realm,n=len(g),blocks=g.block.nunique(),term=t,beta=f.params[t],lo=f.conf_int().loc[t,0],hi=f.conf_int().loc[t,1],p=f.pvalues[t],r2=f.rsquared))
        pd.DataFrame(records).to_csv(out/(label+"_effects.csv"),index=False)
        print("ROUTE_EFFECT "+json.dumps(safe({"model":name,"control":label,"effects":records})),flush=True)
# Matched panel predictions and moderation, not a gate on association claims.
T=["path_wet_fraction","path_reconnection"];P=[("path_wet_fraction","dry6"),("path_wet_fraction","low_precip"),("path_reconnection","dry6")]
terms=T+X
spec={"amount":[],"structure":X,"route":X+T,"interactions":X+T+[a+"*"+b for a,b in P]}
# evaluator also reports global/local estimates; X and T explicitly nested within baseline.
evaluate(z,e,B,terms,P,spec,[("structure","amount"),("route","structure"),("route","amount"),("interactions","route")],o/"matched","RiverATLAS shortest routes to sampled refuge within 20 km, actual monthly JRC checkpoint water, 3x3 windows, >=50% length-weighted observation per month, >=12 observed months, one or more trajectories; association distinguished from transfer. Strict all-sampled checkpoints wet is descriptive sensitivity, not physical fish passage.")
