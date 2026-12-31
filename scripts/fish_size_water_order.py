"""Does the positive temporal richness association concentrate in small-bodied fishes?
Frozen 541-basin incidence and measured MBL. Distinguish absolute richness, composition,
and species-balanced environmental affinity. Not an abundance or individual-size analysis.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_habitat_amount import C,Y,safe
o=Path("size_order_results");o.mkdir(exist_ok=True)
p=pd.read_csv("trait_input/fixed_basin_traits.csv")
z=pd.read_csv("gate_input/full_gate.csv");e=pd.read_csv("gate_input/early_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
assert len(z)==541 and len(e)==365 and not p.duplicated(["basin","sp"]).any()
p=p[p.basin.isin(z.basin)].copy()
q=p.dropna(subset=["SpecCode","FamCode","MBL"]).copy()
assert q.groupby("SpecCode").MBL.nunique().max()==1
s=q.groupby("SpecCode").agg(MBL=("MBL","first"),family=("FamCode","first")).reset_index()
assert len(s)==7379
# Freeze classifications from measured sizes only, without environmental outcomes.
s["absolute_rank"]=s.MBL.rank(pct=True,method="average")
s["family_rank"]=s.groupby("family").MBL.rank(pct=True,method="average")
s["family_n"]=s.groupby("family").SpecCode.transform("size")
s.to_csv(o/"species_size_classes.csv",index=False)
B=[c for c in C if c!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
total=p.groupby("basin").sp.size().rename("native_total")
records=[];aff=[]
def fit(g,scope,cls,cut,mode,base,terms,ys,scale,group="region"):
    cols=list(dict.fromkeys(base+terms));g=g.dropna(subset=cols+ys).copy()
    if group=="block_region":g=g[g.groupby(group)[group].transform("size")>=3]
    mu,sd=scale;X=(g[cols]-mu[cols])/sd[cols];X=X.loc[:,X.std()>1e-10]
    inter=[]
    if mode.endswith("interaction"):
        for a in T[:2]:
            if a in X and "gate_excess" in X:
                k=a+"*gate_excess";X[k]=X[a]*X.gate_excess;inter.append(k)
    X=pd.concat([X,pd.get_dummies(g[group],drop_first=True,dtype=float)],axis=1);X=sm.add_constant(X,has_constant="add")
    if len(g)<X.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:return
    for y in ys:
        if g[y].std(ddof=0)<1e-12:continue
        # Outcomes on natural log count/ratio units, predictors on common SD scale.
        f=sm.OLS(g[y],X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
        for k in terms+inter:
            if k in f.params:records.append(dict(classification=cls,cut=cut,scope=scope,model=mode,group=group,n=len(g),blocks=g.block.nunique(),outcome=y,term=k,beta=float(f.params[k]),lo=float(ci.loc[k,0]),hi=float(ci.loc[k,1]),p=float(f.pvalues[k]),r2=float(f.rsquared)))
for cls,rank in [("absolute","absolute_rank"),("within_family","family_rank")]:
    r=s.copy()
    if cls=="within_family":r=r[r.family_n>=3].copy()
    r["size_class"]=np.select([r[rank]<=1/3,r[rank]>2/3],["small","large"],default="middle")
    a=q.merge(r[["SpecCode","size_class"]],on="SpecCode",validate="many_to_one")
    cnt=pd.crosstab(a.basin,a.size_class).reindex(columns=["small","middle","large"],fill_value=0)
    cnt=cnt.join(total,how="right").fillna(0).reset_index();cnt["known"]=cnt[["small","middle","large"]].sum(axis=1);cnt["coverage"]=cnt.known/cnt.native_total
    for k in ["small","middle","large","known","native_total"]:cnt["log_"+k]=np.log1p(cnt[k])
    cnt["small_large_logratio"]=np.log((cnt.small+.5)/(cnt.large+.5))
    cnt["small_share"]=cnt.small/cnt.known.where(cnt.known>0)
    cnt.to_csv(o/(cls+"_basin_size_counts.csv"),index=False)
    zz=z.merge(cnt,on="basin",validate="one_to_one");ee=e.merge(cnt,on="basin",validate="one_to_one")
    base=B+["coverage"];ys=["log_small","log_middle","log_large","log_known","log_native_total","small_large_logratio","small_share"]
    for cut in [.2,.5]:
        x=zz[zz.known.ge(5)&zz.coverage.ge(cut)].copy();y=ee[ee.known.ge(5)&ee.coverage.ge(cut)].copy()
        late=x[~x.basin.isin(orig.basin)];dis=late[~late.block.isin(orig.block)]
        print("SIZE_FRAME "+json.dumps(safe(dict(classification=cls,cut=cut,full=len(x),early=len(y),late=len(late),disjoint=len(dis),species=int(r.SpecCode.nunique()),size_class_species=r.size_class.value_counts().to_dict(),blocks=int(x.block.nunique())))),flush=True)
        cols=base+T;scale=(x[cols].mean(),x[cols].std(ddof=0).replace(0,1))
        for scope,g in [("global",x),("early",y),("late",late),("late_disjoint",dis)]+[("region:"+k,v) for k,v in x.groupby("region")]:
            for group in (["region","block_region"] if scope=="global" else ["region"]):
                fit(g,scope,cls,cut,"time",base,T,ys,scale,group)
        if cut==.2:
            gatebase=base+["path_wet_fraction","expected_opportunity","gate_observed_share","distance","static_path_access","log_gate_routes"]
            gateT=T+["gate_excess"];gg=x.dropna(subset=gatebase+gateT)
            if len(gg):
                cols=gatebase+gateT;sc=(gg[cols].mean(),gg[cols].std(ddof=0).replace(0,1))
                fit(gg,"global",cls,cut,"gate",gatebase,gateT,ys,sc)
                fit(gg,"global",cls,cut,"gate_interaction",gatebase,gateT,ys,sc)
    # Species-balanced effect: exact prior family x dominant realm x log2 range-size null,
    # this time comparing predefined size classes rather than continuous body length.
    for scope,g in [("global",zz),("early",ee),("late",zz[~zz.basin.isin(orig.basin)]),("late_disjoint",zz[~zz.basin.isin(orig.basin)&~zz.block.isin(orig.block)])]+[("region:"+k,v) for k,v in zz.groupby("region")]:
        for term in T[:2]:
            ctrl=B+[x for x in T if x!=term]+["coverage","log_native_total"]
            g0=g[g.known.ge(3)].dropna(subset=ctrl+[term]).copy()
            if len(g0)<25 or g0.block.nunique()<5:continue
            X=(g0[ctrl]-g0[ctrl].mean())/g0[ctrl].std(ddof=0).replace(0,1)
            X=pd.concat([X,pd.get_dummies(g0.region,drop_first=True,dtype=float)],axis=1);X=sm.add_constant(X,has_constant="add")
            rr=g0[term].to_numpy()-X.to_numpy()@np.linalg.lstsq(X.to_numpy(),g0[term].to_numpy(),rcond=None)[0]
            if rr.std()<1e-12:continue
            g0["exposure"]=rr/rr.std()
            v=a[a.basin.isin(g0.basin)].merge(g0[["basin","region","exposure"]],on="basin",validate="many_to_one")
            if not len(v):continue
            u=v.groupby("SpecCode").agg(cls=("size_class","first"),family=("FamCode","first"),range_n=("basin","size"),exposure=("exposure","mean"),dominant=("region",lambda x:sorted(x.value_counts()[lambda n:n==n.max()].index)[0])).reset_index()
            u["range_bin"]=np.floor(np.log2(u.range_n)).astype(int)
            u["contrast"]=u.cls.map({"small":1.,"middle":0.,"large":-1.})
            groups=[w for _,w in u.groupby(["family","dominant","range_bin"]) if len(w)>=2 and w.contrast.std(ddof=0)>0 and w.exposure.std(ddof=0)>0]
            n=sum(map(len,groups))
            if n<20 or len(groups)<3:continue
            rng=np.random.default_rng(54321);null=np.zeros(1999);obs=0.
            for w in groups:
                x=w.contrast.to_numpy()-w.contrast.mean();y=w.exposure.to_numpy()-w.exposure.mean()
                obs+=float(x@y)
                ids=np.argsort(rng.random((1999,len(w))),axis=1);null+=x[ids]@y
            obs/=n;null/=n
            aff.append(dict(classification=cls,scope=scope,term=term,basins=len(g0),species=len(u),exchange_species=n,groups=len(groups),effect=obs,p=float((1+(np.abs(null)>=abs(obs)).sum())/2000),lo=float(np.quantile(null,.025)),hi=float(np.quantile(null,.975))))
pd.DataFrame(records).to_csv(o/"size_count_effects.csv",index=False);pd.DataFrame(aff).to_csv(o/"size_affinity_null.csv",index=False)
(o/"summary.json").write_text(json.dumps(safe({"effects":records,"affinity":aff}),indent=2,allow_nan=False))
print("SIZE_EFFECTS "+json.dumps(safe(records)),flush=True)
print("SIZE_AFFINITY "+json.dumps(safe(aff)),flush=True)
