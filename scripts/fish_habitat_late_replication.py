"""Late-shard transfer and prediction influence on frozen common-basin panels."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from sklearn.linear_model import Ridge
from fish_habitat_amount import C,Y,safe
o=Path("late_results");o.mkdir(exist_ok=True)
old=pd.read_csv("early/chronology_results/pooled_common_panel.csv");full=pd.read_csv("final/chronology_results/pooled_common_panel.csv")
assert old.basin.is_unique and full.basin.is_unique and len(old)==376 and len(full)==558
T=["recurrence","continuity","graph_far20"];B=C+["within_pixel_variance","variable_draw_share","mean_amount","straight_far20","observed_fraction"]
pairs=list(itertools.combinations(T,2));I=[a+"*"+b for a,b in pairs]
spec={"mean":[],"regularity":[T[0]],"continuity":[T[1]],"graph":[T[2]],"ordering":T[:2],"additive":T,"interactions":T+I,"without_regularity":T[1:],"without_continuity":[T[0],T[2]]}
contrasts=[(k,"mean") for k in ["regularity","continuity","graph","ordering","additive","interactions"]]+[("interactions","additive"),("additive","without_regularity"),("additive","without_continuity"),("additive","ordering")]
for g in [old,full]:assert np.isfinite(g[B+T+[Y]]).all().all()
fresh=full[~full.basin.isin(old.basin)].copy();disjoint=fresh[~fresh.block.isin(old.block)]
overlap=full[full.basin.isin(old.basin)]
assert (overlap.merge(old[["basin","block","region"]],on="basin",suffixes=("","_old")).eval("block == block_old")).all()
alphas=[.1,1,10,100]
R={"early":len(old),"full":len(full),"shared":len(overlap),"new":len(fresh),"new_disjoint":len(disjoint),"new_regions":fresh.region.value_counts().to_dict(),"disjoint_regions":disjoint.region.value_counts().to_dict(),"tests":[]}
preds=[];blockrows=[]
def design(tr,te,smooth):
    enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]]);e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
    u,v,raw1,raw2={},{},{},{}
    for k in B+T:
        sc=StandardScaler().fit(tr[[k]]);h,l=sc.transform(tr[[k]]),sc.transform(te[[k]]);raw1[k],raw2[k]=h,l
        if smooth and k in T+["mean_amount","straight_far20"] and np.unique(h).size>=4:
            sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(h);h,l=sp.transform(h),sp.transform(l)
            sc=StandardScaler().fit(h);h,l=sc.transform(h),sc.transform(l)
        u[k],v[k]=h,l
    for a,b in pairs:
        h,l=raw1[a]*raw1[b],raw2[a]*raw2[b];sc=StandardScaler().fit(h);u[a+"*"+b],v[a+"*"+b]=sc.transform(h),sc.transform(l)
    return {k:(np.column_stack([e1]+[u[j] for j in B+t]),np.column_stack([e2]+[v[j] for j in B+t])) for k,t in spec.items()}
def predict(tr,te,smooth):
    assert not set(tr.block)&set(te.block) and not set(tr.basin)&set(te.basin)
    fold=tr.block.map(lambda k:int(hashlib.sha256(("late_shard_inner_v1:"+str(k)).encode()).hexdigest()[:12],16)%3)
    score={k:np.zeros(len(alphas)) for k in spec};n=0
    for i in range(3):
        u,v=tr[fold.ne(i)],tr[fold.eq(i)]
        if len(u)<30 or len(v)<5:continue
        n+=1
        for k,(h,l) in design(u,v,smooth).items():
            for j,alpha in enumerate(alphas):
                p=Ridge(alpha=alpha).fit(h,u[Y]).predict(l);score[k][j]+=pd.Series((p-v[Y].to_numpy())**2,index=v.index).groupby(v.block).mean().sum()
    assert n
    return pd.DataFrame({k:Ridge(alpha=alphas[int(np.argmin(score[k]))]).fit(h,tr[Y]).predict(l) for k,(h,l) in design(tr,te,smooth).items()},index=te.index)
def score(p,g,label,smooth,train):
    e=p.sub(g[Y],axis=0)**2
    q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=label;q["smooth"]=smooth;preds.append(q)
    for region,h in [("ALL",g)]+list(g.groupby("region")):
        by=e.loc[h.index].groupby(h.block).mean()
        for c,b in contrasts:
            d=by[b]-by[c];n=len(d)
            ci=np.quantile(np.random.default_rng(193).choice(d.to_numpy(),(3000,n),replace=True).mean(axis=1),[.025,.975]).tolist() if n>=10 else [None,None]
            R["tests"].append(dict(split=label,smooth=smooth,region=region,train=train,n=len(h),blocks=n,candidate=c,reference=b,gain=float(d.mean()),ci95=ci,median=float(d.median()),positive=float((d>0).mean()),leave_one_min=float(((d.sum()-d)/(n-1)).min()) if n>1 else None,leave_one_max=float(((d.sum()-d)/(n-1)).max()) if n>1 else None,mse_candidate=float(by[c].mean()),mse_reference=float(by[b].mean())))
            if region=="ALL":
                blockrows.extend(dict(split=label,smooth=smooth,candidate=c,reference=b,block=str(k),gain=float(v)) for k,v in d.items())
for smooth in [False,True]:
    if len(disjoint)>=10:score(predict(old,disjoint,smooth),disjoint,"late_disjoint",smooth,len(old))
    tr=old[~old.block.isin(fresh.block)]
    if len(tr)>=60 and len(fresh)>=10:score(predict(tr,fresh,smooth),fresh,"late_all_purged",smooth,len(tr))
    pp=[]
    for f in range(5):
        tr,te=full[full.fold.ne(f)],full[full.fold.eq(f)]
        if len(tr)>=60 and len(te)>=10:pp.append(predict(tr,te,smooth))
    if len(pp)==5:score(pd.concat(pp).reindex(full.index),full,"full_block_cv",smooth,None)
    for r,g in full.groupby("region"):
        tr=full[~full.region.eq(r)&~full.block.isin(g.block)]
        if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm_out:"+r,smooth,len(tr))
pd.concat(preds).to_csv(o/"predictions.csv",index=False);pd.DataFrame(blockrows).to_csv(o/"block_gains.csv",index=False)
r=safe(R);(o/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
print("LATE_FRAME "+json.dumps({k:v for k,v in r.items() if k!="tests"}),flush=True)
print("LATE_RESULTS "+json.dumps([v for v in r["tests"] if v["region"]=="ALL" and not v["split"].startswith("leave_realm")]),flush=True)
print("LATE_REGION "+json.dumps([v for v in r["tests"] if v["region"]=="ALL" and v["split"].startswith("leave_realm") and v["candidate"] in ["regularity","additive","interactions"] and v["reference"]=="mean"]),flush=True)
