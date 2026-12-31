"""Fish functional composition on frozen water chronology cohorts.
No inferred absences, no trait imputation. Occurrence matrix fixed in trait-label null.
"""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,Y,safe
o=Path("trait_order_results");o.mkdir(exist_ok=True)
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
assert len(p)==93687 and not p.duplicated(["basin","sp"]).any()
p["SpecCode"]=pd.to_numeric(p.code,errors="coerce")
root=Path("fishbase_extension");src=json.loads((root/"summary.json").read_text())
assert src["version"]=="cboettig/fishbase/fb/v26.06/"
def read_raw(t):
    f=root/(t+".parquet")
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==src["tables"][t]["sha256"]
    return pd.read_parquet(f)
sp=read_raw("species");rp=read_raw("reproduc")
ep=Path("habitat_sources/ecology.parquet")
with ep.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()=="a0cc4b3b22e0e55c57b6d63447177ba3cd65e84d71e5c768ac7e3c87d6095cf9"
ec=pd.read_parquet(ep);assert sp.SpecCode.is_unique
def norm(s):return s.fillna("").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
sp["current_name"]=sp.Genus+" "+sp.Species
p=p.merge(sp[["SpecCode","current_name","FamCode"]],on="SpecCode",how="left",validate="many_to_one")
agree=p.current_name.notna()&norm(p.valid_name).eq(norm(p.current_name))
def ref(df,k):return pd.to_numeric(df[k],errors="coerce").gt(0)
def collapse(df,mask,v,name):
    a=df.loc[mask,["SpecCode"]].copy();a[name]=v[mask].astype(float)
    g=a.dropna().groupby("SpecCode")[name].agg(["first","nunique"])
    return g[g["nunique"].eq(1)]["first"].rename(name)
hab=ref(ec,"HabitatsRef")&ec.Stream.isin([0,-1])&ec.Lakes.isin([0,-1])&ec.MarshesSwamps.isin([0,-1])
stream=ec.Stream.eq(-1);lake=ec.Lakes.eq(-1);marsh=ec.MarshesSwamps.eq(-1)
care=rp.ParentalCare.fillna("").str.lower().str.strip();mig=sp.AnaCat.fillna("").str.lower().str.strip()
traits={
 "LakeVsStream":collapse(ec,hab&(lake^stream),lake,"LakeVsStream"),
 "MarshUse":collapse(ec,hab&(stream|lake|marsh),marsh,"MarshUse"),
 "ParentalCare":collapse(rp,ref(rp,"ParentalCareRef")&care.isin(["none","maternal","paternal","biparental"]),care.ne("none"),"ParentalCare"),
 "RiverMigration":collapse(sp,ref(sp,"MigratRef")&mig.isin(["potamodromous","non-migratory"]),mig.eq("potamodromous"),"RiverMigration")}
# Do not infer air breathing negatives from blank or unknown records. Inventory for future enrichment.
air=sp.AirBreathing.fillna("").astype(str).str.strip().str.lower()
print("AIR_BREATHING_INVENTORY "+json.dumps(safe(sp.assign(air=air)[ref(sp,"AirBreathingRef")].air.value_counts().to_dict())),flush=True)
for name,v in traits.items():
    p=p.merge(v,on="SpecCode",how="left",validate="many_to_one");p[name]=p[name].where(agree)
continuous=["MBL","AgeMatMin","Longevity","MaxFec","MaxWeight"]
for t in continuous:p[t]=np.log(pd.to_numeric(p[t],errors="coerce").where(lambda v:v>0)).where(agree)
traits=list(traits)+continuous
p["FamCode"]=p.FamCode.where(agree)
z=pd.read_csv("gate_input/full_gate.csv");e=pd.read_csv("gate_input/early_gate.csv");assert len(z)==541 and len(e)==365
orig=pd.read_csv("spell_input/early_spell_panel.csv")
late=z[~z.basin.isin(orig.basin)];dis=late[~late.block.isin(orig.block)]
p=p[p.basin.isin(z.basin)].copy()
p[["basin","sp","SpecCode","FamCode","valid_name"]+traits].to_csv(o/"fixed_basin_traits.csv",index=False)
B=[c for c in C if c!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
# Composition responses: measured trait mean or measured binary share; count all native species as denominator.
cov=[];support={};records=[];nulls=[]
for t in traits:
    a=p.groupby("basin").agg(total=("sp","size"),measured=(t,"count"),value=(t,"mean")).reset_index()
    a["coverage"]=a.measured/a.total;a["trait"]=t
    cov.append(a)
    q=p[p[t].notna()&p.SpecCode.notna()&p.FamCode.notna()].copy()
    support[t]={"pairs":len(q),"species":int(q.SpecCode.nunique()),"basins_any":int(a.measured.gt(0).sum()),"basins_5_20pct":int((a.measured.ge(5)&a.coverage.ge(.2)).sum()),"basins_5_50pct":int((a.measured.ge(5)&a.coverage.ge(.5)).sum()),"basins_3_any":int(a.measured.ge(3).sum())}
    if t not in continuous:support[t].update(positive_species=int(q.loc[q[t].eq(1),"SpecCode"].nunique()),negative_species=int(q.loc[q[t].eq(0),"SpecCode"].nunique()))
    print("TRAIT_FIXED_SUPPORT "+json.dumps({"trait":t,**support[t]}),flush=True)
    def panel(g):
        v=g.merge(a.drop(columns="trait"),on="basin",validate="one_to_one")
        v["log_native_total"]=np.log1p(v.total)
        return v
    base=B+["coverage","log_native_total"]
    zz,ee=panel(z),panel(e)
    for cut,nmin in [(.2,5),(.5,5),(0.,3)]:
        zz0=zz[zz.coverage.ge(cut)&zz.measured.ge(nmin)].dropna(subset=base+T+["value"])
        ee0=ee[ee.coverage.ge(cut)&ee.measured.ge(nmin)].dropna(subset=base+T+["value"])
        late0=zz0[~zz0.basin.isin(orig.basin)];dis0=late0[~late0.block.isin(orig.block)]
        cols=base+T+["value"];mu=zz0[cols].mean();sd=zz0[cols].std(ddof=0).replace(0,1)
        if not len(zz0):continue
        for scope,g in [("global",zz0),("early",ee0),("late",late0),("late_disjoint",dis0)]+[("region:"+r,g) for r,g in zz0.groupby("region")]:
            for model,base0,terms,pairs in [
              ("time",base,T,[]),
              ("gate",base+["path_wet_fraction","expected_opportunity","gate_observed_share","distance","static_path_access","log_gate_routes"],T+["gate_excess"],[(T[0],"gate_excess")])]:
                if model=="gate" and (scope!="global" or cut!=.2):continue
                cols0=base0+terms;g0=g.dropna(subset=cols0+["value"]).copy()
                # Gate variables have common scale on this measured support; other terms same frozen full scale.
                m=mu.reindex(cols0);s=sd.reindex(cols0)
                for c in cols0:
                    if pd.isna(m[c]):m[c]=g0[c].mean();s[c]=g0[c].std(ddof=0)
                x=(g0[cols0]-m)/s.replace(0,1);x=x.loc[:,x.std()>1e-10]
                inter=[]
                for aa,bb in pairs:
                    if aa in x and bb in x:
                        k=aa+"*"+bb;x[k]=x[aa]*x[bb];inter.append(k)
                x=pd.concat([x,pd.get_dummies(g0.region,drop_first=True,dtype=float)],axis=1);x=sm.add_constant(x,has_constant="add")
                if len(g0)<x.shape[1]+8 or g0.block.nunique()<5 or np.linalg.matrix_rank(x)!=x.shape[1] or g0.value.std(ddof=0)<=1e-12:continue
                f=sm.OLS((g0.value-mu["value"])/sd["value"],x).fit(cov_type="cluster",cov_kwds={"groups":g0.block},use_t=True);ci=f.conf_int()
                for k in terms+inter:
                    if k in f.params:records.append(dict(trait=t,scope=scope,cut=cut,nmin=nmin,model=model,n=len(g0),blocks=g0.block.nunique(),term=k,beta=f.params[k],lo=ci.loc[k,0],hi=ci.loc[k,1],p=f.pvalues[k],r2=f.rsquared))
    # Trait-label null: fixed observed native incidence matrix, family, dominant realm and
    # log2 range-size class. Species equally weighted, no pseudoabsence or independent pair claim.
    def null(g,scope,term):
        ctrl=B+[x for x in T if x!=term]+["coverage","log_native_total"]
        g=g[g.measured.ge(3)].dropna(subset=ctrl+[term]).copy()
        if len(g)<25 or g.block.nunique()<5:return
        X=g[ctrl];X=(X-X.mean())/X.std(ddof=0).replace(0,1)
        X=pd.concat([X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1);X=sm.add_constant(X,has_constant="add")
        rr=g[term].to_numpy()-X.to_numpy()@np.linalg.lstsq(X.to_numpy(),g[term].to_numpy(),rcond=None)[0]
        if np.std(rr)<1e-12:return
        g["exposure"]=rr/np.std(rr);v=q[q.basin.isin(g.basin)].merge(g[["basin","region","exposure"]],on="basin",validate="many_to_one")
        if not len(v):return
        assert v.groupby("SpecCode")[t].nunique().max()==1
        u=v.groupby("SpecCode").agg(trait=(t,"first"),family=("FamCode","first"),range_n=("basin","size"),exposure=("exposure","mean"),dominant=("region",lambda x:sorted(x.value_counts()[lambda n:n==n.max()].index)[0])).reset_index()
        u["range_bin"]=np.floor(np.log2(u.range_n)).astype(int)
        groups=[];indices=[]
        for _,w in u.groupby(["family","dominant","range_bin"]):
            if len(w)>=2 and w.trait.std(ddof=0)>1e-12 and w.exposure.std(ddof=0)>1e-12:
                groups.append(w);indices.extend(w.index)
        if len(indices)<20 or len(groups)<3:return
        u0=u.loc[indices];ts=float(u0.trait.std(ddof=0));es=float(u0.exposure.std(ddof=0))
        if min(ts,es)<1e-12:return
        rng=np.random.default_rng(20261231);draws=np.zeros(999);obs=0.
        for w in groups:
            x=(w.trait.to_numpy()-w.trait.mean())/ts;y=(w.exposure.to_numpy()-w.exposure.mean())/es
            obs+=float(x@y)
            perm=np.argsort(rng.random((999,len(w))),axis=1);draws+=x[perm]@y
        obs/=len(indices);draws/=len(indices)
        nulls.append(dict(trait=t,scope=scope,term=term,basins=len(g),species=len(u),exchange_species=len(indices),groups=len(groups),family_count=int(u0.family.nunique()),observed=obs,null_mean=float(draws.mean()),null_sd=float(draws.std(ddof=1)),p=float((1+(np.abs(draws)>=abs(obs)).sum())/1000),lo=float(np.quantile(draws,.025)),hi=float(np.quantile(draws,.975))))
    for scope,g in [("global",zz),("early",ee),("late",panel(late)),("late_disjoint",panel(dis))]+[("region:"+r,g) for r,g in zz.groupby("region")]:
        for term in T[:2]:null(g,scope,term)
pd.concat(cov).to_csv(o/"trait_coverage.csv",index=False)
def adjust(rows,keys):
    df=pd.DataFrame(rows)
    if len(df):
        df["holm_p"]=df.groupby(keys)["p"].transform(lambda x:multipletests(x,method="holm")[1])
    return df
eff=adjust(records,["scope","cut","nmin","model","term"]);nul=adjust(nulls,["scope","term"])
eff.to_csv(o/"composition_effects.csv",index=False);nul.to_csv(o/"species_label_null.csv",index=False)
summary=safe({"support":support,"effects":eff.to_dict("records"),"null":nul.to_dict("records")})
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("TRAIT_COMPOSITION "+json.dumps(safe(eff.to_dict("records"))),flush=True)
print("TRAIT_NULL "+json.dumps(safe(nul.to_dict("records"))),flush=True)
