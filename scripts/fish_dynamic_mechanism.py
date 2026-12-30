"""Observed-water network decomposition; fixed sample, chronological paths versus snapshot connectivity."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from aquatic_dynamic_access import reachable
o=Path("graph_mechanism");o.mkdir(exist_ok=True)
keys=["series","year","quarter"]
d=pd.read_csv("network_results/both_paired_surveys.csv",dtype={"series":str})
assert not d.duplicated(keys).any()
d["river_block"]=d.file.str.extract(r"^network_(\d+)_")[0];assert d.river_block.notna().all()
s=pd.read_csv("network_states/reach_states.csv").set_index(["reach_id","month"]).state
assert s.index.is_unique
req=pd.concat([d[["file","before0"]].rename(columns={"before0":"months"}),d[["file","before1"]].rename(columns={"before1":"months"})]).drop_duplicates()
def snapshot(ok,edges,root):
    n=len(ok);ij=edges[ok[edges[:,0]]&ok[edges[:,1]]]
    a=csr_matrix((np.ones(len(ij)),(ij[:,0],ij[:,1])),shape=(n,n))
    _,lab=connected_components(a,directed=False)
    sizes=np.bincount(lab[ok],minlength=n)
    wet=int(ok.sum())
    return (float(np.sum(sizes**2)/max(wet,1)/n),float(sizes[lab[root]]/n) if ok[root] else 0.,float(sizes.max()/n))
rows=[]
for file,g in req.groupby("file"):
    with np.load(Path("station_network/networks")/file,allow_pickle=False) as z:ids=z["ids"];edges=z["edges"];root=int(z["root"])
    n=len(ids)
    for months in g.months:
        z=s.reindex(pd.MultiIndex.from_product([ids,months.split(";")],names=["reach_id","month"])).fillna(-1).to_numpy(np.int8).reshape(n,3).T
        known=z>=0;wet=z==1;monthly=wet.sum(1)/np.maximum(known.sum(1),1);joint=known[1:]&known[:-1]
        if not wet[0].any():raise ValueError("Unexpected ineligible initial state")
        row={"file":file,"months":months,"wetmean":float(monthly.mean()),"wetrange":float(np.ptp(monthly)),"wettrend":float(monthly[-1]-monthly[0]),"known":float(known.mean()),"knownmin":float(known.mean(1).min()),"switch":float(((z[1:]!=z[:-1])&joint).sum()/max(joint.sum(),1)),"joint_known":float(joint.mean()),"nodes":n}
        for tag,ok in [("lower",wet),("upper",z!=0)]:
            snaps=np.array([snapshot(x,edges,root) for x in ok])
            for j,name in enumerate(["component","root","largest"]):row[f"static_{tag}_{name}"]=float(snaps[:,j].mean())
            row[f"static_{tag}_core"]=snapshot(ok.all(0),edges,root)[0];row[f"static_{tag}_union"]=snapshot(ok.any(0),edges,root)[0]
            for arm,h in [("actual",z),("reverse",z[[0,2,1]]),("freeze",np.repeat(z[:1],3,axis=0))]:
                for budget in [1,4,12]:
                    v=reachable(h,edges,budget,tag=="upper")
                    for k,val in v.items():row[f"{arm}_{tag}_{budget}_{k}"]=val if k=="continuous_survival" else val/n
        rows.append(row)
g=pd.DataFrame(rows);assert not g.duplicated(["file","months"]).any();g.to_csv(o/"quarters.csv",index=False)
for i in [0,1]:
    z=g.rename(columns={k:f"{k}_{i}" for k in g if k not in ["file","months"]})
    d=d.merge(z,left_on=["file",f"before{i}"],right_on=["file","months"],validate="many_to_one").drop(columns="months")
d["log_n0"]=np.log1p(d.n0)
for k in (2,3,4):d[f"season_{k}"]=(d.quarter==k).astype(float)
for col in g.columns.difference(["file","months","nodes"]):d["delta_"+col]=d[col+"_1"]-d[col+"_0"];d["absdelta_"+col]=d["delta_"+col].abs()
d.to_csv(o/"paired.csv",index=False)
results=[]
def interval(x):
    if len(x)<10:return [None,None]
    return np.quantile(np.random.default_rng(791).choice(x.to_numpy(),size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
for target in ["jaccard","gain_rate","loss_rate"]:
    prefix="absdelta_" if target=="jaccard" else "delta_"
    def feat(cols):return [k+"_0" for k in cols]+[prefix+k for k in cols]
    w=["wetmean","wetrange","wettrend","known","knownmin","switch","joint_known"]
    b=["log_n0","year","season_2","season_3","season_4","nodes_0"]+feat(w)
    static=b+feat([f"static_{tag}_{k}" for tag in ["lower","upper"] for k in ["component","root","core","union"]])
    def dyn(arm,budget):return feat([f"{arm}_{tag}_{budget}_{k}" for tag in ["lower","upper"] for k in ["reach_final","continuous_survival"]])
    models={"water":b,"static":static,"dynamic":static+dyn("actual",4),"reversed":static+dyn("reverse",4),"frozen":static+dyn("freeze",4),"dynamic_speed":static+dyn("actual",4)+dyn("actual",1)+dyn("actual",12)}
    boids=[prefix+"actual_"+k for k in ["distance_per_month","stranded","root_visit_fraction","individual_gain"]]
    models["dynamic_boids"]=models["dynamic"]+boids
    cols=list(dict.fromkeys(c for v in models.values() for c in v))
    z=d.dropna(subset=[target,"source","region","river_block"]+cols).copy();z=z[np.isfinite(z[[target]+cols]).all(axis=1)].sort_values(keys).reset_index(drop=True)
    y=z[target].to_numpy()
    pairs=[("static","water"),("dynamic","static"),("dynamic","water"),("dynamic","reversed"),("dynamic","frozen"),("dynamic_speed","dynamic"),("dynamic_boids","dynamic")]
    def fit(train,test,split,realm):
        pred={m:make_pipeline(StandardScaler(),Ridge(alpha=10.)).fit(z.iloc[train][cs],y[train]).predict(z.iloc[test][cs]) for m,cs in models.items()}
        return pred
    def score(z0,y0,p,split,realm,block):
        er=pd.DataFrame({m:(y0-v)**2 for m,v in p.items()});by=er.groupby(z0[block].astype(str).reset_index(drop=True)).mean()
        for a,b in pairs:
            x=by[b]-by[a]
            results.append({"target":target,"split":split,"region":realm,"n":len(z0),"blocks":len(x),"candidate":a,"reference":b,"gain":float(x.mean()),"ci95":interval(x),"rmse":float(np.sqrt(er[a].mean())),"baseline_rmse":float(np.sqrt(er[b].mean()))})
    for block in ["river_block","source"]:
        if len(z)<100 or z[block].nunique()<10:continue
        pred={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z[block]):
            assert not set(z.iloc[tr][block])&set(z.iloc[te][block])
            p=fit(tr,te,block,"ALL")
            for m in pred:pred[m][te]=p[m]
        assert all(np.isfinite(v).all() for v in pred.values())
        score(z,y,pred,block,"ALL",block)
        for realm in sorted(z.region.unique()):
            m=z.region.eq(realm).to_numpy();score(z.loc[m],y[m],{k:v[m] for k,v in pred.items()},block,realm,block)
    for realm in sorted(z.region.unique()):
        test=z.region.eq(realm);train=~test&~z.river_block.isin(z.loc[test,"river_block"])&~z.source.isin(z.loc[test,"source"])
        tr=np.flatnonzero(train);te=np.flatnonzero(test)
        if len(tr)<100 or len(te)<20 or z.iloc[tr].river_block.nunique()<5:continue
        score(z.iloc[te],y[te],fit(tr,te,"realm",realm),"realm",realm,"river_block")
summary={"quarters":len(g),"pairs":len(d),"results":results,"note":"Reach-budget in hops, not calibrated swimming distances. Reverse changes final month as well as temporal order; unknown bounds are scenarios."}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False));print("GRAPH_MECHANISM "+json.dumps({"quarters":len(g),"pairs":len(d),"results":[x for x in results if x["target"]=="jaccard" and x["region"] in ["ALL","Palearctic","Nearctic"] and x["split"] in ["river_block","realm"]]},allow_nan=False),flush=True)
