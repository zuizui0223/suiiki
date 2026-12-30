"""Frozen risk panel: equal-support comparison of generic and trait-mapped boids."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
o=Path("trait_clock_result");o.mkdir(exist_ok=True)
d=pd.read_csv("graph_mechanism/paired.csv",dtype={"series":str})
q=pd.read_csv("graph_mechanism/quarters.csv")
v=pd.read_csv("migration_transfer/risk_panel.csv",dtype={"series":str})
r=pd.concat([pd.read_csv(p) for p in sorted(Path("trait_clock").glob("shard_*.csv"))],ignore_index=True)
assert len(r)==len(q)*12 and not r.duplicated(["file","months","seed","arm","budget"]).any()
assert set(map(tuple,r[["file","months"]].drop_duplicates().to_numpy()))==set(map(tuple,q[["file","months"]].to_numpy()))
assert (r.groupby(["file","months","arm","budget"]).size()==2).all()
features=["root","active","niche"]
stats=r.groupby(["arm","budget"])[features+["move","km","unknown","stranded"]].mean().reset_index().to_dict("records")
p=r.groupby(["file","months","arm","budget"])[features].mean().unstack(["arm","budget"])
p.columns=[f"{f}_{arm}_{budget}" for f,arm,budget in p.columns];p=p.reset_index()
d["pair"]=np.arange(len(d))
for i in [0,1]:
    z=p.rename(columns={k:f"{k}_{i}" for k in p if k not in ["file","months"]})
    d=d.merge(z,left_on=["file",f"before{i}"],right_on=["file","months"],validate="many_to_one").drop(columns="months")
cols=[c for c in d if any(c.startswith(f"{f}_{arm}_") for f in features for arm in ["actual","neutral","spatial"])]
graph=[f"actual_lower_{b}_{f}_{i}" for b in [4,12] for f in ["reach_final","continuous_survival"] for i in [0,1]]
assert not d.duplicated("pair").any()
v=v.merge(d[["pair","series","year","quarter"]+cols+graph],on=["pair","series","year","quarter"],validate="many_to_one")
assert len(v)==14183
for k in (2,3,4):v[f"season_{k}"]=(v.quarter==k).astype(float)
base=["migratory","year","season_2","season_3","season_4","history_n","history_freq","years_since","log_n0","wet_decline","wet0","wetrange0","wetrange_change","switch0","switch_change","known0","known_change","static_decline","decline","baseline_access"]
for k in ["wet_decline","static_decline","known_change","baseline_access","decline"]:
    v["M_"+k]=v.migratory*v[k];base.append("M_"+k)
# Strong comparator controls for BOTH movement budgets in deterministic graph opportunity.
for b in [4,12]:
    for f in ["reach_final","continuous_survival"]:
        k=f"actual_lower_{b}_{f}";v[k+"_change"]=v[k+"_1"]-v[k+"_0"]
        for j in [k+"_0",k+"_change"]:
            if b==4 and f=="reach_final":continue # already in baseline (sign differs for decline)
            base.append(j);v["M_"+j]=v.migratory*v[j];base.append("M_"+j)
models={"graph":base}
for tag,arm,lo,hi in [("matched","actual",4,12),("swapped","actual",12,4),("uniform4","actual",4,4),("uniform12","actual",12,12),("neutral","neutral",4,12),("spatial","spatial",4,12)]:
    cc=[]
    for f in features:
        for i in [0,1]:
            k=f"{tag}_{f}_{i}";v[k]=np.where(v.migratory.eq(1),v[f"{f}_{arm}_{hi}_{i}"],v[f"{f}_{arm}_{lo}_{i}"])
        k=f"{tag}_{f}_change";v[k]=v[f"{tag}_{f}_1"]-v[f"{tag}_{f}_0"]
        cc += [f"{tag}_{f}_0",k]
    models[tag]=base+cc
comparisons=[("matched",k) for k in models if k!="matched"]+[("neutral","graph"),("uniform4","graph"),("uniform12","graph")]
allcols=list(dict.fromkeys(c for m in models.values() for c in m))
assert np.isfinite(v[allcols]).all().all()
def ci(x):
    if len(x)<10:return [None,None]
    return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
res=[];coverage=[]
for endpoint in ["loss","reappear"]:
 for scope in ["all","referenced"]:
    z=v[v.endpoint.eq(endpoint)&(v.referenced if scope=="referenced" else True)].sort_values(["pair","species_name"]).reset_index(drop=True)
    y=z.y.to_numpy()
    coverage.append(dict(endpoint=endpoint,scope=scope,n=len(z),events=int(y.sum()),pairs=z.pair.nunique(),blocks=z.river_block.nunique()))
    def fit(tr,te):
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
    def score(ix,pr,split,region,block):
        e=pd.DataFrame({m:(y[ix]-p)**2 for m,p in pr.items()});g=z.iloc[ix][block].astype(str).reset_index(drop=True);by=e.groupby(g).mean()
        for a,b in comparisons:
            x=(by[b]-by[a]).to_numpy()
            res.append(dict(endpoint=endpoint,scope=scope,split=split,region=region,n=len(ix),blocks=len(x),candidate=a,reference=b,gain=float(x.mean()),ci95=ci(x),brier=float(e[a].mean()),baseline_brier=float(e[b].mean())))
    for block in ["river_block","source","species_name"]:
        pp={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z[block]):
            assert not set(z.iloc[tr][block])&set(z.iloc[te][block])
            for m,p in fit(tr,te).items():pp[m][te]=p
        assert all(np.isfinite(p).all() for p in pp.values())
        score(np.arange(len(z)),pp,block,"ALL",block)
        if block=="river_block":
            for region in z.region.unique():
                ix=np.flatnonzero(z.region.eq(region));score(ix,{m:p[ix] for m,p in pp.items()},block,region,block)
    for region in z.region.unique():
        test=z.region.eq(region);train=~test&~z.river_block.isin(z.loc[test,"river_block"])&~z.source.isin(z.loc[test,"source"])
        tr=np.flatnonzero(train);te=np.flatnonzero(test)
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:continue
        score(te,fit(tr,te),"realm",region,"river_block")
s=dict(quarters=len(q),runs=len(r),coverage=coverage,simulation=stats,predictions=res,notes="Four vs twelve decisions per month are hypothetical; fixed 12 ticks per month for all models. Niche score is heldout per-clock individual log score relative to pooled utilization, with inactive ticks zero. Agent inactivity is not death; the same simulated agents may become active on rewetting. Spatial null preserves root, initial states, monthly amounts and per-node missingness. No trait mapping chosen using test outcomes.")
(o/"summary.json").write_text(json.dumps(s,indent=2,allow_nan=False,default=lambda x:x.item()))
r.to_csv(o/"simulation.csv",index=False)
pd.DataFrame(res).to_csv(o/"prediction.csv",index=False)
print("TRAIT_CLOCK_RESULT "+json.dumps(dict(quarters=len(q),runs=len(r),coverage=coverage,simulation=stats,predictions=[x for x in res if x["scope"]=="all" and x["candidate"]=="matched" and x["region"] in ["ALL","Palearctic","Nearctic"] and (x["reference"]=="graph" or x["split"]=="river_block" and x["region"]=="ALL")]),default=lambda x:x.item()),flush=True)
