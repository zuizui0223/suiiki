"""Trait-specific water exposure conditional on continuous body length.
Observed native presences only; species equal-weight, family/realm/range strata FE.
No movement observations or inferred absences.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("multi_trait_results");o.mkdir(exist_ok=True)
z=pd.read_csv("gate_input/full_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
p=pd.read_csv("trait_input/fixed_basin_traits.csv")
assert len(z)==541 and not p.duplicated(["basin","sp"]).any()
traits=["RiverMigration","LakeVsStream","MarshUse","ParentalCare"]
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
p=p[p.basin.isin(z.basin)].copy()
m=p.dropna(subset=["SpecCode","FamCode","MBL"])
assert m.groupby("SpecCode").MBL.nunique().max()==1
s=m.drop_duplicates("SpecCode").MBL
p["Size"]=(p.MBL-s.mean())/s.std(ddof=0)
frames=[];rec=[];basinrec=[];pred=[]
def scope(g):
    late=g[~g.basin.isin(orig.basin)]
    return [("global",g),("early",g[g.basin.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in g.groupby("region")]
def basedesign(g,cols,pairs,mu,sd):
    x=(g[cols]-mu)/sd
    for a,b in pairs:x[a+"*"+b]=x[a]*x[b]
    return x
def basinfit(g,x,lab,setting,t,focal):
    X=x.loc[:,x.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    if len(g)<X.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:return
    f=sm.OLS(g.share,X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
    ci=f.conf_int()
    for k in focal:
        if k in f.params:basinrec.append(dict(trait=t,setting=setting,scope=lab,term=k,n=len(g),blocks=g.block.nunique(),beta=f.params[k],lo=ci.loc[k,0],hi=ci.loc[k,1],p=f.pvalues[k]))
def speciesfit(g,x,v,lab,setting,t,focal):
    d=v[v.basin.isin(g.basin)].merge(g[["basin","region"]],on="basin",validate="many_to_one")
    if len(g)<20 or g.block.nunique()<5 or not len(d):return
    u=d.groupby("SpecCode").agg(size=("Size","first"),trait=(t,"first"),family=("FamCode","first"),range_n=("basin","size"),dominant=("region",lambda a:sorted(a.value_counts().loc[lambda q:q==q.max()].index)[0]))
    u["range_bin"]=np.floor(np.log2(u.range_n)).astype(int)
    u["stratum"]=u.groupby(["family","dominant","range_bin"]).ngroup()
    # Identify within-stratum contrasts with both ecological categories.
    u=u[u.groupby("stratum").trait.transform("nunique").eq(2)].copy()
    if len(u)<35 or u.family.nunique()<5:return
    u["size2"]=u["size"]**2
    u["size_trait"]=u["size"]*u.trait
    cols=["size","size2","trait","size_trait"]
    X=u[cols]-u.groupby("stratum")[cols].transform("mean")
    if np.linalg.matrix_rank(X)!=len(cols):return
    for k in focal:
        if k not in x or x[k].std(ddof=0)<1e-10:continue
        W=pd.concat([x.drop(columns=k),pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
        W=sm.add_constant(W,has_constant="add").to_numpy()
        r=x[k].to_numpy();r=r-W@np.linalg.lstsq(W,r,rcond=None)[0]
        if r.std()<1e-10:continue
        r=r/r.std()
        expo=d.merge(pd.DataFrame({"basin":g.basin.to_numpy(),"e":r}),on="basin").groupby("SpecCode").e.mean()
        yy=expo.reindex(u.index);yy=yy-yy.groupby(u.stratum).transform("mean")
        f=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":u.family},use_t=True)
        ci=f.conf_int()
        # Trait main effect at global mean size; size x trait is difference of linear size slopes.
        for term in ["trait","size_trait"]:
            rec.append(dict(trait=t,setting=setting,scope=lab,exposure=k,term=term,n=len(u),families=u.family.nunique(),strata=u.stratum.nunique(),basins=len(g),beta=f.params[term],lo=ci.loc[term,0],hi=ci.loc[term,1],p=f.pvalues[term]))
for t in traits:
    v=p.dropna(subset=["SpecCode","FamCode",t,"Size"]).copy()
    assert v.groupby("SpecCode")[t].nunique().max()==1 and v[t].isin([0,1]).all()
    a=p.groupby("basin").sp.size().rename("total").to_frame().join(v.groupby("basin").agg(known=(t,"size"),share=(t,"mean"),mean_size=("Size","mean")),how="left").reset_index()
    a["coverage"]=a.known/a.total;a["log_total"]=np.log1p(a.total)
    h=z.merge(a,on="basin",validate="one_to_one")
    for setting,base,terms,pairs in [
        ("static",B+["coverage","log_total","mean_size"],T,[(k,"graph_far20") for k in T]),
        ("route",B+Q+["coverage","log_total","mean_size"],T+["gate_excess"],[(k,"gate_excess") for k in T])]:
        cols=list(dict.fromkeys(base+terms))
        gg=h[h.known.ge(5)&h.coverage.ge(.10)].replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["share"]).copy()
        mu=gg[cols].mean();sd=gg[cols].std(ddof=0).replace(0,1)
        for lab,g in scope(gg):
            vv=v[v.basin.isin(g.basin)]
            nsp=vv.drop_duplicates("SpecCode")
            frames.append(dict(trait=t,setting=setting,scope=lab,basins=len(g),blocks=g.block.nunique(),species=len(nsp),positive=int(nsp[t].sum()),negative=int((1-nsp[t]).sum()),coverage_median=g.coverage.median()))
            if len(g)<10:continue
            for mode,pp in [("additive",[]),("interaction",pairs)]:
                x=basedesign(g,cols,pp,mu,sd)
                focal=terms if not pp else [a+"*"+b for a,b in pp]
                basinfit(g,x,lab,setting+":"+mode,t,focal)
                speciesfit(g,x,v,lab,setting+":"+mode,t,focal)
def save(rows,name,keys=None):
    df=pd.DataFrame(rows)
    if keys and len(df):df["holm_p"]=df.groupby(keys)["p"].transform(lambda x:multipletests(x,method="holm")[1])
    df.to_csv(o/(name+".csv"),index=False)
    print(name.upper()+" "+json.dumps(safe(df.to_dict("records"))),flush=True)
save(frames,"multi_frames");save(rec,"multi_species",["setting","scope","term"]);save(basinrec,"multi_basin",["setting","scope"])
