"""Observed monthly time-respecting accessibility and native-fish basin macroecology."""
import json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.formula.api as smf
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from statsmodels.stats.multitest import multipletests
sys.path.insert(0,"boids_bridge/validation_aquatic_bridge")
from aquatic_dynamic_access import reachable
o=Path("fish_dynamic");o.mkdir(exist_ok=True)
m=json.loads(Path("river_agent/landscapes/manifest.json").read_text());assert len(m["landscapes"])==1307
v=pd.read_csv("monthly_original/observed_reach_months.csv",usecols=["basin","node","month","state"])
assert len(v)==2275056 and (v.state>=0).sum()==1481557 and not v.duplicated(["basin","node","month"]).any()
months=[f"{y}_{k:02}" for y in [2022,2023,2024] for k in range(1,13)]
groups={k:g for k,g in v.groupby("basin",sort=False)}
rows=[]
for item in m["landscapes"]:
    basin=item["basin"]
    with np.load(Path("river_agent/landscapes")/item["file"],allow_pickle=False) as z:ids=z["ids"];edges=z["edges"]
    s=groups[basin].pivot(index="month",columns="node",values="state").reindex(index=months,columns=np.arange(len(ids))).fillna(-1).to_numpy(np.int8)
    known=s>=0;wet=s==1;orig=np.flatnonzero(wet[0]);n=len(ids)
    rec={"basin":basin,"local_nodes":n,"local_edges":len(edges),"known_fraction":float(known.mean()),"min_month_coverage":float(known.mean(1).min()),"known_wet_fraction":float(wet.sum()/max(known.sum(),1)),"initial_wet_fraction":len(orig)/n}
    tier="excluded"
    if len(orig):
        if known.mean()>=.8 and known.mean(1).min()>=.5:tier="strict"
        elif known.mean()>=.65 and known.mean(1).min()>=.25:tier="moderate"
        elif known.mean()>=.55 and known.mean(1).min()>=.1:tier="exploratory"
    rec["tier"]=tier
    if tier!="excluded":
        i,j=edges.T;mat=csr_matrix((np.ones(len(i)),(i,j)),shape=(n,n));_,lab=connected_components(mat,directed=False)
        potential=float(np.bincount(lab)[lab[orig]].mean());rec["static_reachable"]=potential
        for uncertainty in [False,True]:
            label="upper" if uncertainty else "lower";a=reachable(s,edges,4,uncertainty)
            rec["access_"+label]=a["reach_mean"]/potential;rec["persistence_"+label]=a["continuous_survival"]
            null_space=[];null_time=[]
            for seed in range(20261229,20261232):
                rng=np.random.default_rng(seed+200000);perm=np.arange(n)
                for k in [-1,0,1]:
                    ix=np.flatnonzero(s[0]==k);perm[ix]=rng.permutation(ix)
                order=np.concatenate([[0],rng.permutation(np.arange(1,12)),rng.permutation(np.arange(12,24)),rng.permutation(np.arange(24,36))])
                assert np.array_equal(s[0],s[0,perm])
                null_space.append(reachable(s[:,perm],edges,4,uncertainty)["reach_mean"]/potential)
                null_time.append(reachable(s[order],edges,4,uncertainty)["reach_mean"]/potential)
            rec["spatial_gain_"+label]=rec["access_"+label]-float(np.mean(null_space));rec["temporal_gain_"+label]=rec["access_"+label]-float(np.mean(null_time))
        assert rec["access_lower"]<=rec["access_upper"]+1e-9
    rows.append(rec)
g=pd.DataFrame(rows);g.to_csv(o/"accessibility.csv",index=False)
a=pd.read_csv("water_network/network_integrated_panel.csv");assert len(a)==2530 and a.basin.is_unique
x=a.merge(g,on="basin",validate="one_to_one");assert len(x)==1307
# Exact current FishBase ID plus name matching; source-reference-backed trait coding.
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False);p["SpecCode"]=pd.to_numeric(p.code,errors="coerce")
root=Path("fishbase_extension");src=json.loads((root/"summary.json").read_text());assert src["version"]=="cboettig/fishbase/fb/v26.06/"
def verify(f,h):
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==h
f=root/"species.parquet";verify(f,src["tables"]["species"]["sha256"]);sp=pd.read_parquet(f);assert sp.SpecCode.is_unique
f=Path("habitat_sources/ecology.parquet");verify(f,"a0cc4b3b22e0e55c57b6d63447177ba3cd65e84d71e5c768ac7e3c87d6095cf9");ec=pd.read_parquet(f)
def norm(s):return s.fillna("").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
sp["current_name"]=sp.Genus+" "+sp.Species
p=p.merge(sp[["SpecCode","current_name","AnaCat","MigratRef"]],on="SpecCode",how="left",validate="many_to_one")
p=p[p.current_name.notna()&norm(p.valid_name).eq(norm(p.current_name))&p.Family.notna()].drop_duplicates(["basin","SpecCode"]).copy()
mig=p.AnaCat.fillna("").str.strip().str.lower();p["migration"]=np.where(pd.to_numeric(p.MigratRef,errors="coerce").gt(0)&mig.isin(["potamodromous","non-migratory"]),mig.eq("potamodromous").astype(float),np.nan)
hab=pd.to_numeric(ec.HabitatsRef,errors="coerce").gt(0)&ec.Stream.isin([0,-1])&ec.Lakes.isin([0,-1]);stream=ec.Stream.eq(-1);lake=ec.Lakes.eq(-1)
t=ec.loc[hab&(stream^lake),["SpecCode"]].copy();t["stream"]=stream[hab&(stream^lake)].astype(float)
t=t.groupby("SpecCode").stream.agg(["first","nunique"]);p=p.merge(t[t["nunique"].eq(1)]["first"].rename("stream"),on="SpecCode",how="left",validate="many_to_one")
# Family-centered measured species traits, then within-basin mean; not phylogenetic.
for trait in ["migration","stream"]:
    z=p[["SpecCode","Family",trait]].dropna().drop_duplicates("SpecCode")
    z[trait+"_centered"]=z[trait]-z.groupby("Family")[trait].transform("mean")
    p=p.merge(z[["SpecCode",trait+"_centered"]],on="SpecCode",how="left",validate="many_to_one")
    h=p.groupby("basin").agg(**{trait+"_mean":(trait,"mean"),trait+"_n":(trait,"count"),trait+"_centered":(trait+"_centered","mean")}).reset_index()
    x=x.merge(h,on="basin",how="left",validate="one_to_one");x[trait+"_coverage"]=x[trait+"_n"]/x.native_species
x.to_csv(o/"integrated_panel.csv",index=False)
controls=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","log_river_density","graph_far20","known_fraction","known_wet_fraction","initial_wet_fraction","static_reachable","local_nodes"]
def fit(d,y,term):
    cols=[y,term]+controls+["region","block"];z=d[cols].dropna().copy();z=z[np.isfinite(z[[y,term]+controls]).all(axis=1)]
    rec={"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict()}
    if len(z)<80 or z.block.nunique()<12 or z[y].std()<1e-12 or z[term].std()<1e-12:return {**rec,"status":"INSUFFICIENT"}
    act=[k for k in controls if z[k].std()>1e-12];z["y"]=(z[y]-z[y].mean())/z[y].std();z["term"]=(z[term]-z[term].mean())/z[term].std()
    for k in act:z[k]=(z[k]-z[k].mean())/z[k].std()
    fm="y ~ term + "+" + ".join(act)+" + C(region)"
    mod=smf.ols(fm,data=z)
    if len(z)<5*mod.exog.shape[1] or np.linalg.matrix_rank(mod.exog)<mod.exog.shape[1]:return {**rec,"status":"INSUFFICIENT_DESIGN"}
    fit=mod.fit(cov_type="cluster",cov_kwds={"groups":z.block,"use_correction":True,"df_correction":True},use_t=True);ci=fit.conf_int().loc["term"]
    return {**rec,"status":"FIT","beta":float(fit.params.term),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues.term)}
res=[]
for panel,sel in [("strict",x.tier.eq("strict")),("strict_moderate",x.tier.isin(["strict","moderate"])),("all",x.tier.ne("excluded"))]:
    for response in ["log_native_species","migration_centered","stream_centered"]:
        d=x[sel&~x.prior_gauge_frame].copy()
        if response!="log_native_species":
            t=response.split("_")[0];d=d[d[t+"_n"].ge(5)&d[t+"_coverage"].ge(.2)]
        for term in ["access_lower","access_upper","spatial_gain_lower","temporal_gain_lower"]:
            res.append({"panel":panel,"response":response,"term":term,**fit(d,response,term)})
prim=[z for z in res if z["panel"]=="strict_moderate" and z["term"]=="access_lower" and z["status"]=="FIT"]
if prim:
    for z,pv in zip(prim,multipletests([z["p"] for z in prim],method="holm")[1]):z["holm_p"]=float(pv)
summary={"tier_counts":g.tier.value_counts().to_dict(),"eligible_regions":x[x.tier.ne("excluded")].region.value_counts().to_dict(),"trait_support":{t:{"species":int(p.loc[p[t].notna(),"SpecCode"].nunique()),"eligible_basins":int((x.tier.ne("excluded")&x[t+"_n"].ge(5)&x[t+"_coverage"].ge(.2)).sum())} for t in ["migration","stream"]},"models":res}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False));print("FISH_DYNAMIC_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
