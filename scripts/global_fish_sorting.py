"""Conditional trait sorting in the measured subset, fixed species ranges and basin-family richness.
Distinct estimand from frozen whole-assemblage model; taxonomic grouping, not phylogeny.
"""
import json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
out=Path("macro_sorting");out.mkdir(exist_ok=True)
d=pd.read_csv("macro_results/analysis_panel.csv")
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
assert d.basin.is_unique and len(d)==331
target="low_persistence_excess"
ctrl=["seasonal_cv","annual_cv","anomaly_cv","low_month_fraction","zero_month_fraction","log_specific_flow","log_area","abs_lat","bio1","bio4","bio12","bio15"]
cats=["region","climate_type"]
def residuals(cut):
    x=d[d.basin_coverage.ge(cut)].dropna(subset=ctrl+cats+[target]).copy()
    x=x[np.isfinite(x[ctrl+[target]]).all(axis=1)]
    cs=x[ctrl].std(ddof=0);ks=cs[cs.gt(1e-12)].index
    X=np.column_stack([np.ones(len(x)),(x[ks]-x[ks].mean())/cs[ks],pd.get_dummies(x[cats],drop_first=True,dtype=float)])
    assert np.linalg.matrix_rank(X)==X.shape[1]
    y=x[target].to_numpy();r=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    x["h_resid"]=r
    x["h_resid"]=x.groupby("region").h_resid.transform(lambda q:(q-q.mean())/q.std(ddof=0) if q.std(ddof=0)>1e-12 else np.nan)
    return x.dropna(subset=["h_resid"])
def region_setup(x,trait):
    # All records use original strict-ID-and-name measured trait values, no supplementation.
    h=x.set_index("basin").h_resid.to_dict()
    q=p[p.basin.isin(h)&p[trait].notna()&p[trait].gt(0)&p.Family.notna()&p.code.notna()].copy()
    q=q.drop_duplicates(["basin","code"])
    q["logtrait"]=np.log(q[trait])
    rec=[];groups=[]
    for family,g in q.groupby("Family"):
        g2=g.groupby("code").agg(val=("logtrait","first"),basins=("basin",lambda z:set(z)),spread=("logtrait","nunique"))
        assert g2.spread.max()==1
        if len(g2)<2 or g2.val.std(ddof=0)<=1e-12:continue
        sets=g2.basins.tolist()
        # Require some feasible exchange; not simply presence of two species.
        if not any(a-b and b-a for i,a in enumerate(sets) for b in sets[i+1:]):continue
        j=len(rec)
        for (_,v) in g2.iterrows():rec.append((v.basins,float(v.val-g2.val.mean())))
        groups.append(list(range(j,len(rec))))
    n=len(rec);r={"basins":len(x),"all_measured_species":int(q.code.nunique()),"exchange_family_species":n,"exchange_families":len(groups),"blocks":int(x.block.nunique())}
    if len(x)<8 or n<20 or len(groups)<2 or r["blocks"]<3:return r,None
    raw=np.array([z[1] for z in rec]);sd=raw.std(ddof=0)
    if sd<=1e-12:return r,None
    hids={k:i for i,k in enumerate(sorted(h))};hv=np.array([h[k] for k in sorted(h)])
    sets=[{hids[k] for k in z[0]} for z in rec]
    w=raw/sd/np.array([len(v) for v in sets])/n
    obs=float(sum(w[i]*sum(hv[k] for k in v) for i,v in enumerate(sets)))
    return r,(sets,w,hv,groups,obs)
def sample(prep,seed,draws=199):
    orig,w,h,groups,obs=prep;n=len(orig)
    weights=np.array([len(g) for g in groups],float);weights/=weights.sum()
    # Draw group index in batches to avoid Python overhead. Curveball trades preserve both margins.
    rng=np.random.default_rng(seed);sets=[v.copy() for v in orig];score=obs
    def trades(count):
        nonlocal score
        for k in rng.choice(len(groups),size=count,p=weights):
            g=groups[k];i,j=rng.choice(g,2,replace=False)
            a,b=sets[i],sets[j];aonly=a-b;bonly=b-a
            if not aonly or not bonly:continue
            union=np.array(sorted(aonly|bonly),dtype=int)
            rng.shuffle(union)
            ai=set(union[:len(aonly)]);bj=set(union[len(aonly):])
            change=float(sum(h[t] for t in ai)-sum(h[t] for t in aonly))
            score+=(w[i]-w[j])*change
            sets[i]=(a&b)|ai;sets[j]=(a&b)|bj
    trades(20*n)
    vals=[]
    for _ in range(draws):
        trades(2*n);vals.append(float(score))
    # Verify exact margins, group by group, and score against direct calculation.
    assert all(len(a)==len(b) for a,b in zip(orig,sets))
    for g in groups:
        assert np.array_equal(np.bincount([k for i in g for k in orig[i]],minlength=len(h)),np.bincount([k for i in g for k in sets[i]],minlength=len(h)))
    direct=sum(w[i]*sum(h[k] for k in v) for i,v in enumerate(sets))
    assert abs(direct-score)<1e-8
    return np.array(vals)
def stat(obs,chains):
    a=chains.ravel();m=float(a.mean());sd=float(a.std(ddof=1))
    if sd<=1e-12:return {"status":"DEGENERATE_NULL"}
    delta=obs-m
    lag=[float(np.corrcoef(v[:-1],v[1:])[0,1]) for v in chains if v.std()>0]
    return {"status":"FIT","observed":obs,"null_mean":m,"delta":delta,"null_sd":sd,"z_null":delta/sd,"p_two_sided":float((1+np.sum(np.abs(a-m)>=abs(delta)))/(1+len(a))),"null_draws":len(a),"chain_mean_span_sd":float(np.ptp(chains.mean(axis=1))/sd),"max_abs_lag1":max(map(abs,lag),default=None)}
result={"scope":"Measured-species subset conditional on family, regional occupancy, species basin count, and basin-family measured richness; not community-average or causal. 4 independent curveball chains, 199 draws each; habitat residual adjusts standard hydro and climate controls; primary basin coverage 0.5, sensitivity 0.2.","cuts":{}}
for ci,cut in enumerate([.5,.2]):
    x=residuals(cut);rr={}
    for ti,trait in enumerate(["AgeMatMin","Longevity","MaxFec","MBL"]):
        regions={};nulls=[];observed=[]
        for ri,(region,g) in enumerate(x.groupby("region")):
            r,prep=region_setup(g,trait)
            if prep is None:r["status"]="INSUFFICIENT_CONDITIONAL_SUPPORT"
            else:
                chains=np.array([sample(prep,20261229+100000*ci+10000*ti+100*ri+k) for k in range(4)])
                st=stat(prep[-1],chains);r.update(st)
                if st["status"]=="FIT":
                    nulls.append(chains);observed.append(prep[-1])
            regions[str(region)]=r
            print("REGION_SORTING "+json.dumps({"cut":cut,"trait":trait,"region":region,**r},allow_nan=False),flush=True)
        globalstat=stat(float(np.mean(observed)),np.mean(nulls,axis=0)) if len(nulls)>=3 else {"status":"INSUFFICIENT_REGIONS"}
        globalstat["regions"]=len(nulls)
        rr[trait]={"regional":regions,"equal_region_global":globalstat}
    prim=["AgeMatMin","Longevity","MaxFec"]
    adj=multipletests([rr[t]["equal_region_global"].get("p_two_sided",1.) for t in prim],method="holm")[1]
    for t,ap in zip(prim,adj):
        if rr[t]["equal_region_global"]["status"]=="FIT":rr[t]["equal_region_global"]["holm_p"]=float(ap)
    result["cuts"][str(cut)]=rr
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("GLOBAL_FISH_SORTING "+json.dumps(result,allow_nan=False),flush=True)
