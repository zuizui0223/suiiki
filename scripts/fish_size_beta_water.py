"""Matched-basin and within-block spatial beta diversity.
Native species incidence only: spatial turnover, not measured temporal turnover.
"""
from pathlib import Path
import json,itertools
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.optimize import linear_sum_assignment
from fish_habitat_amount import C,Y,safe
o=Path("beta_size_results");o.mkdir(exist_ok=True)
z=pd.read_csv("gate_input/full_gate.csv");e=pd.read_csv("gate_input/early_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
p=pd.read_csv("trait_input/fixed_basin_traits.csv");s=pd.read_csv("size_input/species_size_classes.csv")
assert len(z)==541 and len(e)==365 and s.SpecCode.is_unique and not p.duplicated(["basin","sp"]).any()
p=p.merge(s[["SpecCode","absolute_rank","family_rank","family_n"]],on="SpecCode",how="left",validate="many_to_one")
for key,rank in [("abs","absolute_rank"),("fam","family_rank")]:
    p[key]=np.select([p[rank].le(1/3),p[rank].gt(2/3)],["small","large"],default="middle")
    p[key]=p[key].where(p[rank].notna()&((p.family_n>=3) if key=="fam" else True))
sets={};coverage={}
for basin,g in p.groupby("basin"):
    d={"all":set(g.sp)}
    for k in ("abs","fam"):
        for c in ("small","middle","large"):d[k+"_"+c]=set(g.loc[g[k].eq(c),"sp"])
        d[k+"_known"]=set(g.loc[g[k].notna(),"sp"])
    sets[basin]=d;coverage[basin]={k:len(d[k+"_known"])/len(d["all"]) for k in ("abs","fam")}
assert set(z.basin)<=set(sets)
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
cols=B+T;mu=z[cols].mean();sd=z[cols].std(ddof=0).replace(0,1)
def beta(a,b):
    j=len(a&b);x=len(a-b);y=len(b-a)
    sor=(x+y)/(2*j+x+y) if 2*j+x+y else np.nan
    sim=min(x,y)/(j+min(x,y)) if j+min(x,y) else np.nan
    return sor,sim,sor-sim,x,y,j
def test():
    sor,sim,nest,x,y,j=beta({1,2},{1,3})
    assert sor==.5 and sim==.5 and nest==0 and x==y==j==1
    sor,sim,nest,*_=beta({1,2},{1})
    assert abs(sor-1/3)<1e-12 and sim==0 and nest==sor
test()
def makepair(a,b):
    # Direction fixed by dry excess before inspecting species composition.
    if (a.dry6_excess,str(a.basin))<(b.dry6_excess,str(b.basin)):a,b=b,a
    A=sets[a.basin];B0=sets[b.basin]
    r={"high":a.basin,"low":b.basin,"block":a.block,"region":a.region}
    for c in cols:
        d=(getattr(a,c)-getattr(b,c))/sd[c];r["d_"+c]=d;r["abs_"+c]=abs(d)
    r["balance_rms"]=float(np.sqrt(np.mean([r["d_"+c]**2 for c in B])))
    if hasattr(a,"basin_lat") and hasattr(a,"basin_lon"):
        lat1,lon1,lat2,lon2=np.deg2rad([a.basin_lat,a.basin_lon,b.basin_lat,b.basin_lon])
        v=np.sin((lat2-lat1)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon2-lon1)/2)**2
        r["distance_km"]=6371*2*np.arcsin(np.sqrt(np.clip(v,0,1)))
    for k in ["all"]+[t+"_"+v for t in ("abs","fam") for v in ("small","middle","large")]:
        sor,sim,nest,x,y,j=beta(A[k],B0[k])
        r.update({k+"_sor":sor,k+"_sim":sim,k+"_nest":nest,k+"_only_high":x,k+"_only_low":y,k+"_shared":j,k+"_richdiff":np.log1p(len(A[k]))-np.log1p(len(B0[k]))})
    for k in ("abs","fam"):
        r[k+"_coverage_min"]=min(coverage[a.basin][k],coverage[b.basin][k])
        r[k+"_known_min"]=min(len(A[k+"_known"]),len(B0[k+"_known"]))
        high=A["all"]-B0["all"];low=B0["all"]-A["all"]
        h=len(A[k+"_known"]&high);l=len(B0[k+"_known"]&low)
        r[k+"_exclusive_known_min"]=min(h,l)
        # Compare actual exclusive small/large species, not total composition.
        r[k+"_exclusive_size_logodds"]=np.log((len(A[k+"_small"]&high)+.5)/(len(A[k+"_large"]&high)+.5))-np.log((len(B0[k+"_small"]&low)+.5)/(len(B0[k+"_large"]&low)+.5))
        r[k+"_turnover_diff"]=r[k+"_small_sim"]-r[k+"_large_sim"]
        r[k+"_richdiff_diff"]=r[k+"_small_richdiff"]-r[k+"_large_richdiff"]
    return r
def pairs(g,matched):
    out=[]
    for _,v in g.groupby(["region","block"]):
        v=v.sort_values(["dry6_excess","basin"])
        if len(v)<2:continue
        if matched:
            n=len(v)//2;lo=v.iloc[:n];hi=v.iloc[-n:]
            # Greedy-free minimum total standardized covariate distance; only dry contrast used for split.
            M=(((hi[B].to_numpy()[:,None,:]-lo[B].to_numpy()[None,:,:])/sd[B].to_numpy())**2).mean(axis=2)
            i,j=linear_sum_assignment(M);A=list(hi.itertuples(index=False));L=list(lo.itertuples(index=False))
            out.extend(makepair(A[x],L[y]) for x,y in zip(i,j))
        else:
            out.extend(makepair(a,b) for a,b in itertools.combinations(v.itertuples(index=False),2))
    return pd.DataFrame(out)
late=z[~z.basin.isin(orig.basin)];dis=late[~late.block.isin(orig.block)]
results=[];frames=[]
def infer(q,scope,mode,y,features):
    # Re-used basins remain inside the same cluster, so cluster on geographic block.
    g=q.dropna(subset=[y]+features).copy()
    if len(g)<len(features)+8 or g.block.nunique()<5 or g[y].std(ddof=0)<1e-12:return
    X=g[features];X=X.loc[:,X.std()>1e-12]
    X=pd.concat([X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    if len(g)<X.shape[1]+8 or np.linalg.matrix_rank(X)!=X.shape[1]:return
    f=sm.OLS(g[y],X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
    for k in [v for v in features if "excess" in v]:
        if k in f.params:results.append(dict(scope=scope,mode=mode,outcome=y,n=len(g),blocks=g.block.nunique(),term=k,beta=f.params[k],lo=ci.loc[k,0],hi=ci.loc[k,1],p=f.pvalues[k],r2=f.rsquared))
def descriptive(q,scope,mode,y):
    g=q.dropna(subset=[y]);v=g.groupby("block")[y].mean().to_numpy()
    if len(v)<5:return
    rng=np.random.default_rng(20261231);null=(rng.choice([-1,1],size=(4999,len(v)))*v).mean(1);obs=v.mean()
    ci=np.quantile(rng.choice(v,size=(4999,len(v)),replace=True).mean(1),[.025,.975])
    results.append(dict(scope=scope,mode=mode,outcome=y,n=len(g),blocks=len(v),term="paired_mean",beta=obs,lo=ci[0],hi=ci[1],p=(1+np.sum(np.abs(null)>=abs(obs)))/5000))
for scope,g in [("global",z),("early",e),("late",late),("late_disjoint",dis)]+[("region:"+r,g) for r,g in z.groupby("region")]:
    g=g.dropna(subset=cols)
    for mode in ("matched","all_pairs"):
        q=pairs(g,mode=="matched")
        if not len(q):continue
        q.to_csv(o/(scope.replace(":","_")+"_"+mode+".csv"),index=False)
        frames.append(dict(scope=scope,mode=mode,n=len(q),blocks=q.block.nunique(),contrast_median=q.d_dry6_excess.median(),balance_rms_median=q.balance_rms.median(),balance_signed={c:float(q["d_"+c].mean()) for c in B},abs_size_pairs=int((q.abs_coverage_min.ge(.2)&q.abs_known_min.ge(5)).sum())))
        signed=["d_"+c for c in T+B];absolute=["abs_"+c for c in T+B]
        if "distance_km" in q:
            q["log_distance"]=np.log1p(q.distance_km);signed+=["log_distance"];absolute+=["log_distance"]
        # Turnover vs nestedness in actual native assemblages, spatial gradient only.
        for y in ["all_sor","all_sim","all_nest"]:
            infer(q,scope,mode,y,absolute)
        if mode=="matched":
            descriptive(q,scope,mode,"all_richdiff")
            infer(q,scope,mode,"all_richdiff",signed)
        for k in ("abs","fam"):
            a=q[q[k+"_coverage_min"].ge(.2)&q[k+"_known_min"].ge(5)].copy()
            for y in [k+"_small_sim",k+"_large_sim",k+"_turnover_diff"]:
                infer(a,scope,mode,y,absolute)
            if mode=="matched":
                for y in [k+"_small_richdiff",k+"_large_richdiff",k+"_richdiff_diff"]:
                    descriptive(a,scope,mode,y);infer(a,scope,mode,y,signed)
                w=a[a[k+"_exclusive_known_min"].ge(3)]
                descriptive(w,scope,mode,k+"_exclusive_size_logodds");infer(w,scope,mode,k+"_exclusive_size_logodds",signed)
pd.DataFrame(frames).to_csv(o/"frames.csv",index=False);pd.DataFrame(results).to_csv(o/"effects.csv",index=False)
(o/"summary.json").write_text(json.dumps(safe({"frames":frames,"effects":results}),indent=2,allow_nan=False))
print("BETA_SIZE_FRAME "+json.dumps(safe(frames)),flush=True)
print("BETA_SIZE_EFFECTS "+json.dumps(safe(results)),flush=True)
