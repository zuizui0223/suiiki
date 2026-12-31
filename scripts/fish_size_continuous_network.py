"""Continuous measured fish length, relative-to-family length; no inferred absences.
Basin composition + species-balanced trait label null; route gate on identical support.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("continuous_size_results");o.mkdir(exist_ok=True)
z=pd.read_csv("gate_input/full_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
p=pd.read_csv("trait_input/fixed_basin_traits.csv");s=pd.read_csv("size_input/species_size_classes.csv")
assert len(z)==541 and s.SpecCode.is_unique and len(s)==7379 and not p.duplicated(["basin","sp"]).any()
s["absolute"]=(s.MBL-s.MBL.mean())/s.MBL.std(ddof=0)
s["relative"]=(s.MBL-s.groupby("family").MBL.transform("mean"))/s.MBL.std(ddof=0)
s.loc[s.family_n<3,"relative"]=np.nan
p=p.merge(s[["SpecCode","absolute","relative"]],on="SpecCode",how="left",validate="many_to_one")
# Enforce verified measured trait record rather than borrow an unmatched occurrence.
p.loc[p.MBL.isna()|p.FamCode.isna(),["absolute","relative"]]=np.nan
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
effects=[];nulls=[];frames=[];transfer=[]
def scales(g,base,terms,pairs):
    cols=list(dict.fromkeys(base+terms));mu=g[cols].mean();sd=g[cols].std(ddof=0).replace(0,1)
    return mu,sd
def design(g,base,terms,pairs,scale):
    cols=list(dict.fromkeys(base+terms));mu,sd=scale
    x=(g[cols]-mu)/sd
    for a,b in pairs:x[a+"*"+b]=x[a]*x[b]
    return x
def subsets(g):
    late=g[~g.basin.isin(orig.basin)]
    return [("global",g),("early",g[g.basin.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in g.groupby("region")]
def reg(g,x,scope,cls,setting,focal):
    X=x.loc[:,x.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    if len(g)<X.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:return
    f=sm.OLS(g.value,X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
    ci=f.conf_int()
    for t in focal:
        if t in f.params:effects.append(dict(cls=cls,setting=setting,scope=scope,n=len(g),blocks=g.block.nunique(),term=t,beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t]))
def null(g,x,scope,cls,setting,focal):
    if len(g)<25 or g.block.nunique()<5:return
    d=p.loc[p[cls].notna() & p.basin.isin(g.basin),["basin","SpecCode","FamCode",cls]].merge(g[["basin","region"]],on="basin",validate="many_to_one")
    if not len(d):return
    d["dominant"]=d.groupby("SpecCode").region.transform(lambda a:sorted(a.value_counts().loc[lambda v:v==v.max()].index)[0])
    u=d.groupby("SpecCode").agg(size=(cls,"first"),family=("FamCode","first"),range_n=("basin","size"),dominant=("dominant","first"))
    u["range_bin"]=np.floor(np.log2(u.range_n)).astype(int)
    strata=[v for _,v in u.groupby(["family","dominant","range_bin"]) if len(v)>=2 and v["size"].std(ddof=0)>1e-10]
    n=sum(map(len,strata))
    if n<20 or len(strata)<3:return
    for t in focal:
        if t not in x or x[t].std(ddof=0)<1e-10:continue
        W=pd.concat([x.drop(columns=t),pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
        W=sm.add_constant(W,has_constant="add").to_numpy()
        r=x[t].to_numpy();r=r-W@np.linalg.lstsq(W,r,rcond=None)[0]
        if r.std()<1e-10:continue
        r=r/r.std()
        exposure=d.merge(pd.DataFrame({"basin":g.basin.to_numpy(),"expo":r}),on="basin").groupby("SpecCode").expo.mean()
        rng=np.random.default_rng(4928);obs=0.;draw=np.zeros(1999)
        for v in strata:
            a=v["size"].to_numpy();a=a-a.mean();b=exposure.loc[v.index].to_numpy();b=b-b.mean()
            obs+=a@b
            perm=np.argsort(rng.random((1999,len(v))),axis=1);draw+=a[perm]@b
        obs/=n;draw/=n
        nulls.append(dict(cls=cls,setting=setting,scope=scope,term=t,basins=len(g),species=len(u),exchange_species=n,groups=len(strata),beta=obs,p=(1+(np.abs(draw)>=abs(obs)).sum())/2000,lo=np.quantile(draw,.025),hi=np.quantile(draw,.975)))
def predict(g,base,terms,pairs,setting,cls):
    # Fixed ridge penalty, scalers fit only on training basins.
    specs={"baseline":base,"additive":base+terms,"interaction":base+terms+[a+"*"+b for a,b in pairs]}
    if setting=="route":specs["time"]=base+T
    contrasts=[("additive","baseline"),("interaction","additive")]
    if setting=="route":contrasts.append(("additive","time"))
    def run(tr,te,label):
        if len(tr)<50 or len(te)<10 or set(tr.block)&set(te.block):return
        scale=scales(tr,base,terms,pairs);A=design(tr,base,terms,pairs,scale);D=design(te,base,terms,pairs,scale)
        enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]])
        a,b=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
        out={}
        for k,v in specs.items():
            f=Ridge(alpha=10).fit(np.column_stack([A[v],a]),tr.value)
            out[k]=(f.predict(np.column_stack([D[v],b]))-te.value.to_numpy())**2
        for candidate,reference in contrasts:
            d=pd.DataFrame({"block":te.block.to_numpy(),"gain":out[reference]-out[candidate]}).groupby("block").gain.mean().to_numpy()
            ci=np.quantile(np.random.default_rng(773).choice(d,(1999,len(d)),replace=True).mean(1),[.025,.975])
            transfer.append(dict(cls=cls,setting=setting,split=label,n=len(te),blocks=len(d),candidate=candidate,reference=reference,gain=d.mean(),lo=ci[0],hi=ci[1]))
    tr=g[g.basin.isin(orig.basin)];te=g[~g.basin.isin(orig.basin)&~g.block.isin(orig.block)]
    run(tr,te,"early_to_disjoint")
    for r,te in g.groupby("region"):
        run(g[~g.region.eq(r)&~g.block.isin(te.block)],te,"leave_region:"+str(r))
for cls in ("absolute","relative"):
    a=p.groupby("basin").agg(total=("sp","size"),known=(cls,"count"),value=(cls,"mean")).reset_index()
    a["coverage"]=a.known/a.total;a["log_total"]=np.log1p(a.total)
    h=z.merge(a,on="basin",validate="one_to_one")
    for setting,base,terms,pairs in [
        ("static",B+["coverage","log_total"],T,[(t,"graph_far20") for t in T]),
        ("route",B+Q+["coverage","log_total"],T+["gate_excess"],[(t,"gate_excess") for t in T])]:
        cols=list(dict.fromkeys(base+terms))
        gg=h[h.known.ge(5)&h.coverage.ge(.2)].replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["value"]).copy()
        scale=scales(gg,base,terms,pairs);focal=terms+[a+"*"+b for a,b in pairs]
        for scope,g in subsets(gg):
            frames.append(dict(cls=cls,setting=setting,scope=scope,n=len(g),blocks=g.block.nunique(),species=p.loc[p.basin.isin(g.basin)&p[cls].notna(),"SpecCode"].nunique()))
            if len(g)<10:continue
            for name,pp in [("additive",[]),("interaction",pairs)]:
                x=design(g,base,terms,pp,scale);ff=terms+[a+"*"+b for a,b in pp]
                reg(g,x,scope,cls,setting+":"+name,ff)
                # Label permutation on the same fixed incidence, targeted additive and interaction terms.
                null(g,x,scope,cls,setting+":"+name,ff if name=="additive" else ff[len(terms):])
        predict(gg,base,terms,pairs,setting,cls)
def save(rows,name,keys=None):
    df=pd.DataFrame(rows)
    if keys and len(df):df["holm_p"]=df.groupby(keys)["p"].transform(lambda x:multipletests(x,method="holm")[1])
    df.to_csv(o/(name+".csv"),index=False)
    print(name.upper()+" "+json.dumps(safe(df.to_dict("records"))),flush=True)
save(frames,"size_frames");save(effects,"size_effects",["cls","setting","scope"]);save(nulls,"size_null",["cls","setting","scope"]);save(transfer,"size_transfer")
