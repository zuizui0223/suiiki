"""Conditional trait sorting in the measured subset, fixed species ranges and basin-family richness.
Distinct estimand from frozen whole-assemblage model; taxonomic grouping, not phylogeny.
"""
import json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
out=Path("macro_habitat_sorting");out.mkdir(exist_ok=True)
d=pd.read_csv("macro_results/analysis_panel.csv")
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
assert d.basin.is_unique and len(d)==331
import hashlib
root=Path("fishbase_extension")
src=json.loads((root/"summary.json").read_text())
assert src["version"]=="cboettig/fishbase/fb/v26.06/"
def read_raw(t):
    f=root/(t+".parquet")
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==src["tables"][t]["sha256"]
    return pd.read_parquet(f)
sp=read_raw("species");rp=read_raw("reproduc")
ep=Path("habitat_sources/ecology.parquet")
with ep.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()=="a0cc4b3b22e0e55c57b6d63447177ba3cd65e84d71e5c768ac7e3c87d6095cf9"
ec=pd.read_parquet(ep);assert sp.SpecCode.is_unique
def norm(s):return s.fillna("").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\\s+"," ",regex=True).str.strip()
sp["current_name"]=sp.Genus+" "+sp.Species
p["SpecCode"]=pd.to_numeric(p.code,errors="coerce")
p=p.merge(sp[["SpecCode","current_name"]],on="SpecCode",how="left",validate="many_to_one")
p=p[p.current_name.notna()&norm(p.valid_name).eq(norm(p.current_name))&p.Family.notna()].copy()
def positive_ref(df,k):return pd.to_numeric(df[k],errors="coerce").gt(0)
def collapse(df,mask,v,name):
    a=df.loc[mask,["SpecCode"]].copy();a[name]=v[mask].astype(float)
    a=a.dropna();g=a.groupby("SpecCode")[name].agg(["first","nunique"])
    return g[g["nunique"].eq(1)]["first"].rename(name)
# Lake versus stream: both or neither excluded; marsh use versus other cited freshwater habitat.
hab=positive_ref(ec,"HabitatsRef")&ec.Stream.isin([0,-1])&ec.Lakes.isin([0,-1])&ec.MarshesSwamps.isin([0,-1])
stream=ec.Stream.eq(-1);lake=ec.Lakes.eq(-1);marsh=ec.MarshesSwamps.eq(-1)
care=rp.ParentalCare.fillna("").str.lower().str.strip()
mig=sp.AnaCat.fillna("").str.lower().str.strip()
traits={
 "LakeVsStream":collapse(ec,hab&(lake^stream),lake,"LakeVsStream"),
 "MarshUse":collapse(ec,hab&(stream|lake|marsh),marsh,"MarshUse"),
 "ParentalCare":collapse(rp,positive_ref(rp,"ParentalCareRef")&care.isin(["none","maternal","paternal","biparental"]),care.ne("none"),"ParentalCare"),
 "RiverMigration":collapse(sp,positive_ref(sp,"MigratRef")&mig.isin(["potamodromous","non-migratory"]),mig.eq("potamodromous"),"RiverMigration")}
counts={}
for name,z in traits.items():
    p=p.merge(z,on="SpecCode",how="left",validate="many_to_one")
    counts[name]={"native_exact_ids":int(p.loc[p[name].notna(),"SpecCode"].nunique()),"positive_ids":int(p.loc[p[name].eq(1),"SpecCode"].nunique()),"negative_ids":int(p.loc[p[name].eq(0),"SpecCode"].nunique())}
print("HABITAT_TRAIT_SUPPORT "+json.dumps(counts),flush=True)
# exp coding ensures the inherited positive-value and log transform yields exactly 0/1.
for k in traits:p[k]=np.exp(p[k])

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
def region_setup(x,trait,degree,size_mode):
    h=x.set_index("basin").h_resid.to_dict()
    xy=x.set_index("basin")[["basin_lat","basin_lon"]]
    block=(np.floor(xy.basin_lat/degree).astype(int).astype(str)+":"+np.floor(xy.basin_lon/degree).astype(int).astype(str)).to_dict()
    q=p[p.basin.isin(h)&p[trait].notna()&p[trait].gt(0)&p.Family.notna()&p.code.notna()].copy()
    q=q.drop_duplicates(["basin","code"]);q["logtrait"]=np.log(q[trait])
    if size_mode!="all":q=q[q.MBL.notna()&q.MBL.gt(0)].copy()
    q["geo_block"]=q.basin.map(block)
    totals=q.groupby("code").basin.nunique()
    species=q.groupby(["Family","code"]).agg(logtrait=("logtrait","first"),MBL=("MBL","first")).reset_index()
    species["center"]=species.logtrait-species.groupby("Family").logtrait.transform("mean")
    if size_mode=="adjusted":
        species["logsize"]=np.log(species.MBL)
        z=species.logsize-species.groupby("Family").logsize.transform("mean")
        denom=float(z@z)
        if denom>1e-12:species["center"]-=z*float(z@species.center)/denom
    centered=species.set_index("code").center.to_dict()
    rec=[];groups=[];active=set();families=set();blocks=set()
    for (family,bl),g in q.groupby(["Family","geo_block"]):
        g2=g.groupby("code").agg(basins=("basin",lambda z:set(z)))
        if len(g2)<2:continue
        sets=g2.basins.tolist()
        if not any(a-b and b-a for i,a in enumerate(sets) for b in sets[i+1:]):continue
        if np.std([centered[k] for k in g2.index])<=1e-12:continue
        j=len(rec)
        for code,v in g2.iterrows():
            rec.append((v.basins,code));active.add(code)
        groups.append(list(range(j,len(rec))));families.add(family);blocks.add(bl)
    n=len(active)
    r={"basins":len(x),"all_measured_species":int(q.code.nunique()),"exchange_family_species":n,"exchange_families":len(families),"blocks":len(blocks),"exchange_species_block_rows":len(rec),"family_block_groups":len(groups)}
    if len(x)<8 or n<20 or len(families)<2 or len(blocks)<3:return r,None
    sd=np.std([centered[k] for k in sorted(active)])
    if sd<=1e-12:return r,None
    hids={k:i for i,k in enumerate(sorted(h))};hv=np.array([h[k] for k in sorted(h)])
    sets=[{hids[k] for k in z[0]} for z in rec]
    w=np.array([centered[code]/sd/totals[code]/n for _,code in rec])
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
result={"scope":"Exploratory reference-backed habitat and reproductive traits; spatially and taxonomically conditioned. Lake-vs-stream excludes dual use; marsh 0 is database coded absence, not verified unsuitable; parental care and within-river migration require explicit source. Body-size adjustment is within-family species-level linear residualization in the size-known subset, not causal mediation.","source_support":counts,"cuts":{}}
for ci,(cut,degree,size_mode) in enumerate([(.5,20,"all"),(.2,20,"all"),(.5,20,"matched"),(.5,20,"adjusted")]):
    x=residuals(cut);rr={}
    for ti,trait in enumerate(list(traits)):
        regions={};nulls=[];observed=[]
        for ri,(region,g) in enumerate(x.groupby("region")):
            r,prep=region_setup(g,trait,degree,size_mode)
            if prep is None:r["status"]="INSUFFICIENT_CONDITIONAL_SUPPORT"
            else:
                chains=np.array([sample(prep,20261229+100000*ci+10000*ti+100*ri+k) for k in range(4)])
                st=stat(prep[-1],chains);r.update(st)
                if st["status"]=="FIT":
                    nulls.append(chains);observed.append(prep[-1])
            regions[str(region)]=r
            print("REGION_SORTING "+json.dumps({"cut":cut,"degree":degree,"size_mode":size_mode,"trait":trait,"region":region,**r},allow_nan=False),flush=True)
        globalstat=stat(float(np.mean(observed)),np.mean(nulls,axis=0)) if len(nulls)>=3 else {"status":"INSUFFICIENT_REGIONS"}
        globalstat["regions"]=len(nulls)
        rr[trait]={"regional":regions,"equal_region_global":globalstat}
    prim=list(traits)
    adj=multipletests([rr[t]["equal_region_global"].get("p_two_sided",1.) for t in prim],method="holm")[1]
    for t,ap in zip(prim,adj):
        if rr[t]["equal_region_global"]["status"]=="FIT":rr[t]["equal_region_global"]["holm_p"]=float(ap)
    result["cuts"][f"{cut}_{degree}_{size_mode}"]=rr
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("GLOBAL_HABITAT_SORTING "+json.dumps(result,allow_nan=False),flush=True)
