"""Joint temporal ordering and observed river-route opportunity on matched basins.
Route wetness is satellite checkpoint coverage proxy, not physical passage.
"""
from pathlib import Path
import json,math
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_habitat_amount import C,Y,safe
from fish_mosaic_eval import evaluate
o=Path("joint_results");o.mkdir(exist_ok=True)
months=[f"{y}_{m:02}" for y in (2022,2023,2024) for m in range(1,13)]
s=pd.read_csv("route_input/route_months.csv")
k=pd.read_csv("route_input/route_metrics.csv")
assert not s.duplicated(["path","month"]).any() and k.path.is_unique
def route_order(g,threshold):
    x=g.set_index("month").reindex(months);v=x.fraction.where(x.cover>=.5).to_numpy()
    good=np.isfinite(v)
    if good.sum()<12:return {}
    isopen=v>=threshold;adj=good[:-1]&good[1:]
    # Permute observed checkpoint fraction across observed months within each path-year.
    # Counts of open/closed, mean water coverage and missingness remain exactly fixed.
    n=good.reshape(3,12).sum(1);nopen=(isopen&good).reshape(3,12).sum(1)
    expected=0.;obs=0
    for j in np.flatnonzero(adj):
        a,b=j//12,(j+1)//12
        if a==b:expected+=(n[a]-nopen[a])*nopen[a]/(n[a]*(n[a]-1))
        else:expected+=(1-nopen[a]/n[a])*nopen[b]/n[b]
        obs+=int(not isopen[j] and isopen[j+1])
    co=(x.dynamic_wet.eq(1)&x.stable_wet.eq(1)).to_numpy()&good
    return {"open":float(isopen[good].mean()),"reopen_excess":float((obs-expected)/adj.sum()) if adj.sum()>=6 else np.nan,
            "co_open":float(isopen[co].mean()) if co.sum()>=3 else np.nan,"co_path_fraction":float(v[co].mean()) if co.sum()>=3 else np.nan,
            "n_adj":int(adj.sum())}
def test():
    x=pd.DataFrame({"month":months,"fraction":np.tile(np.r_[np.zeros(6),np.ones(6)],3),"cover":1.,"dynamic_wet":1.,"stable_wet":1.})
    a=route_order(x,.8);assert a["open"]==.5 and a["reopen_excess"]<0 and a["co_open"]==.5
test()
rec=[]
for pid,g in s.groupby("path"):
    row={"path":pid}
    for t in (.5,.8,.9):
        suff=str(int(100*t))
        row.update({a+suff:b for a,b in route_order(g,t).items()})
    rec.append(row)
a=pd.DataFrame(rec).merge(k[["path","basin","cohort"]],on="path",validate="one_to_one")
metrics=[c for c in a.columns if c not in ["path","basin","cohort"]]
a.to_csv(o/"path_order.csv",index=False)
h=a.groupby(["cohort","basin"],as_index=False)[metrics].mean()
# Keep original route summaries and original pre-route 541/365 panel for selection accounting.
h=h.merge(pd.read_csv("route_input/basin_route_metrics.csv"),on=["cohort","basin"],validate="one_to_one")
h.to_csv(o/"basin_joint_route_metrics.csv",index=False)
def panel(cohort):
    q=pd.read_csv("ordering_input/"+cohort+"_ordering.csv")
    assert q.basin.is_unique
    q=q.merge(h[h.cohort.eq(cohort)].drop(columns="cohort"),on="basin",how="left",validate="one_to_one")
    q["log_routes"]=np.log1p(q.routes)
    return q
z,e=panel("full"),panel("early");assert len(z)==541 and len(e)==365
early_original=pd.read_csv("spell_input/early_spell_panel.csv")
B=[c for c in C if c!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20"]
N=["dry6_null","wet3_null","interannual_variance"]
Q=["path_observed_share","distance","static_path_access","log_routes"]
T=["dry6_excess","wet3_excess","calendar_excess"]
# Spatial route coverage adjusted first; route average wet amount also adjusted in primary model.
base=B+N+Q+["path_wet_fraction"]
z.to_csv(o/"full_joint.csv",index=False);e.to_csv(o/"early_joint.csv",index=False)
records=[];frames={};contr=[]
def effects(g0,scope,base,T,D,interaction,scale,group,threshold,model):
    cols=list(dict.fromkeys(base+T+D));g=g0.dropna(subset=cols+[Y]).copy()
    if group=="block_region":g=g[g.groupby(group)[group].transform("size")>=3]
    mu,sd=scale
    v=(g[cols]-mu[cols])/sd[cols]
    v=v.loc[:,v.std()>1e-10]
    I=[]
    if interaction:
        for p in D:
            if T[0] in v and p in v:
                key=T[0]+"*"+p;v[key]=v[T[0]]*v[p];I.append(key)
    v=pd.concat([v,pd.get_dummies(g[group],drop_first=True,dtype=float)],axis=1)
    v=sm.add_constant(v,has_constant="add")
    if len(g)<v.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(v)!=v.shape[1]:
        return
    f=sm.OLS((g[Y]-mu[Y])/sd[Y],v).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
    ci=f.conf_int()
    for term in T+D+I:
        if term not in f.params:continue
        records.append(dict(threshold=threshold,scope=scope,model=model,group=group,interaction=interaction,n=len(g),blocks=g.block.nunique(),term=term,beta=f.params[term],lo=ci.loc[term,0],hi=ci.loc[term,1],p=f.pvalues[term],r2=f.rsquared,delta_r2=float(f.rsquared-sm.OLS((g[Y]-mu[Y])/sd[Y],v.drop(columns=term)).fit().rsquared)))
    if interaction:
        for p in D:
            key=T[0]+"*"+p
            if key not in f.params:continue
            for quant in (.2,.5,.8):
                val=float(((g[p]-mu[p])/sd[p]).quantile(quant))
                L=np.zeros(len(f.params));L[f.params.index.get_loc(T[0])]=1;L[f.params.index.get_loc(key)]=val
                a=f.t_test(L);c=a.conf_int()[0]
                contr.append(dict(threshold=threshold,scope=scope,model=model,group=group,route_term=p,quantile=quant,raw_route_value=float(g[p].quantile(quant)),dry_slope=float(a.effect.item()),lo=float(c[0]),hi=float(c[1])))
for threshold in (80,50,90):
    D=["open"+str(threshold),"reopen_excess"+str(threshold)]
    cols=base+T+D+["recurrence","continuity"]
    zz=z.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+[Y]);ee=e.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+[Y])
    late=zz[~zz.basin.isin(early_original.basin)];disjoint=late[~late.block.isin(early_original.block)]
    frames[str(threshold)]={"full":len(zz),"early":len(ee),"late":len(late),"disjoint":len(disjoint),"blocks":int(zz.block.nunique()),"regions":zz.region.value_counts().to_dict(),"quantiles":zz[D+["path_wet_fraction"]].quantile([0,.25,.5,.75,1]).to_dict()}
    scale=(zz[cols+[Y]].mean(),zz[cols+[Y]].std(ddof=0).replace(0,1))
    for scope,g in [("global",zz),("early",ee),("late",late),("late_disjoint",disjoint)]+[("region:"+r,g) for r,g in zz.groupby("region")]:
        if threshold!=80 and scope!="global":continue
        for label,b in [("amount_and_route_amount",base),("beyond_lag",base+["recurrence","continuity"])]:
            for interaction in (False,True):
                for group in (["region","block_region"] if scope=="global" else ["region"]):
                    effects(g,scope,b,T,D,interaction,scale,group,threshold,label)
    # Heterogeneity via pooled nuisance coefficients, region-specific focal slopes.
    if threshold==80 and len(zz)>0:
        # Partial pooling not assumed; omit very sparse region slopes and keep all regions as intercepts.
        g=zz.copy();mu,sd=scale;x=(g[base+T+D]-mu[base+T+D])/sd[base+T+D];x=x.loc[:,x.std()>1e-10]
        focal=[T[0]]+D
        for term in focal:
            if term not in x:continue
            counts=g.groupby("region").agg(n=("basin","size"),blocks=("block","nunique"))
            eligible=counts[(counts.n>=15)&(counts.blocks>=5)].index.tolist()
            if len(eligible)<2:continue
            ref=eligible[0];d=x.copy();d=pd.concat([d,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
            for realm in eligible[1:]:d[term+":"+realm]=x[term]*g.region.eq(realm)
            d=sm.add_constant(d,has_constant="add")
            if len(g)<d.shape[1]+8 or np.linalg.matrix_rank(d)!=d.shape[1]:continue
            f=sm.OLS((g[Y]-mu[Y])/sd[Y],d).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
            for realm in eligible:
                L=np.zeros(len(f.params));L[f.params.index.get_loc(term)]=1
                if realm!=ref:L[f.params.index.get_loc(term+":"+realm)]=1
                a=f.t_test(L);c=a.conf_int()[0]
                records.append(dict(threshold=80,scope="pooled_region:"+realm,model="varying_slope",group="region",interaction=False,n=int(counts.loc[realm,"n"]),blocks=int(counts.loc[realm,"blocks"]),term=term,beta=float(a.effect.item()),lo=float(c[0]),hi=float(c[1]),p=float(a.pvalue.item()),r2=f.rsquared))
    if threshold==80:
        P=[(T[0],p) for p in D];I=[a+"*"+b for a,b in P]
        spec={"baseline":[],"time":T,"network":D,"joint":T+D,"interaction":T+D+I}
        evaluate(zz,ee,base+["recurrence","continuity"],T+D,P,spec,[("time","baseline"),("network","baseline"),("joint","time"),("joint","network"),("interaction","joint")],o/"transfer","Annual pixel water counts fixed for basin ordering; annual route wet counts/mean fixed for route reopening excess; route opportunity = share of months >=80% sampled length-weighted wet, adjusted by mean route wet amount. Separate time, dynamic route, additive and interaction models, same support.")
pd.DataFrame(records).to_csv(o/"effects.csv",index=False);pd.DataFrame(contr).to_csv(o/"marginal_slopes.csv",index=False)
summary=safe({"frames":frames,"effects":records,"marginal_slopes":contr})
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("JOINT_FRAME "+json.dumps(safe(frames)),flush=True)
print("JOINT_EFFECTS "+json.dumps(safe(records)),flush=True)
print("JOINT_SLOPES "+json.dumps(safe(contr)),flush=True)
