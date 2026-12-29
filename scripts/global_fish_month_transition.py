"""Local monthly transitions with asymmetric detection evidence and observation-mask matched spatial controls."""
import json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.formula.api as smf
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from statsmodels.stats.multitest import multipletests
sys.path.insert(0,"boids_bridge/validation_aquatic_bridge")
from aquatic_dynamic_access import reachable
o=Path("fish_transition");o.mkdir(exist_ok=True)
m=json.loads(Path("river_agent/landscapes/manifest.json").read_text());assert len(m["landscapes"])==1307
v=pd.read_csv("monthly_original/observed_reach_months.csv",usecols=["basin","node","month","state","wet","valid","total","tiles","expected_tiles"])
assert len(v)==2275056 and (v.state>=0).sum()==1481557 and not v.duplicated(["basin","node","month"]).any()
assert (v.wet<=v.valid).all() and (v.valid<=v.total).all()
# Positive detection needs one observed water pixel; no-water retains original high-coverage rule.
v["asym"]=v.state
v.loc[(v.wet>0)&(v.valid>0),"asym"]=1
assert (v.loc[v.state.eq(0),"asym"]==0).all()
months=[f"{y}_{k:02}" for y in [2022,2023,2024] for k in range(1,13)]
groups={k:g for k,g in v.groupby("basin",sort=False)}
rows=[];pairs=[]
for item in m["landscapes"]:
    basin=item["basin"]
    with np.load(Path("river_agent/landscapes")/item["file"],allow_pickle=False) as z:ids=z["ids"];edges=z["edges"]
    n=len(ids);i,j=edges.T;mat=csr_matrix((np.ones(len(i)),(i,j)),shape=(n,n));_,lab=connected_components(mat,directed=False);sizes=np.bincount(lab)
    ss={k:groups[basin].pivot(index="month",columns="node",values=k).reindex(index=months,columns=np.arange(n)).fillna(-1).to_numpy(np.int8) for k in ["state","asym"]}
    for rule,s in ss.items():
        known=s>=0;wet=s==1
        rec={"basin":basin,"rule":rule,"local_nodes":n,"local_edges":len(edges),"known_fraction":float(known.mean()),"min_month_coverage":float(known.mean(1).min()),"known_wet_fraction":float(wet.sum()/max(known.sum(),1))}
        pp=[]
        for t in range(35):
            a,b=s[t:t+2];both=(a>=0)&(b>=0);orig=np.flatnonzero(a==1)
            if min((a>=0).mean(),(b>=0).mean())<.5 or both.mean()<.4 or len(orig)==0:continue
            potential=float(sizes[lab[orig]].mean())
            r={"basin":basin,"rule":rule,"month":months[t],"year":int(months[t][:4]),"static_reachable":potential,"initial_wet_fraction":len(orig)/n,"known_pair":float(both.mean()),"observed_wetting":float(((a==0)&(b==1)).sum()/both.sum()),"observed_drying":float(((a==1)&(b==0)).sum()/both.sum())}
            for allow in [False,True]:
                label="upper" if allow else "lower"
                actual=reachable(np.stack([a,b]),edges,4,allow)["reach_final"]/potential
                frozen=reachable(np.stack([a,a]),edges,4,allow)["reach_final"]/potential
                null=[]
                for seed in range(3):
                    rng=np.random.default_rng(20261229+seed+100*t);bp=b.copy()
                    for k in [-1,0,1]:
                        ix=np.flatnonzero((a==k)&(b>=0));bp[ix]=rng.permutation(b[ix])
                    assert np.array_equal(bp<0,b<0)
                    null.append(reachable(np.stack([a,bp]),edges,4,allow)["reach_final"]/potential)
                r["access_"+label]=actual;r["transition_gain_"+label]=actual-frozen;r["spatial_gain_"+label]=actual-float(np.mean(null))
            assert r["access_lower"]<=r["access_upper"]+1e-10
            pp.append(r)
        rec["pairs"]=len(pp);rec["years"]=len({r["year"] for r in pp});rec["tier"]="eligible" if len(pp)>=12 and rec["years"]>=2 else "excluded"
        if pp:
            h=pd.DataFrame(pp)
            for col in ["static_reachable","initial_wet_fraction","known_pair","observed_wetting","observed_drying","access_lower","access_upper","transition_gain_lower","transition_gain_upper","spatial_gain_lower","spatial_gain_upper"]:rec[col]=float(h[col].mean())
        rows.append(rec);pairs.extend(pp)
g=pd.DataFrame(rows);assert len(g)==2614;g.to_csv(o/"accessibility.csv",index=False);pd.DataFrame(pairs).to_csv(o/"transitions.csv",index=False)
a=pd.read_csv("water_network/network_integrated_panel.csv");assert len(a)==2530 and a.basin.is_unique
x=a.merge(g,on="basin",validate="one_to_many");assert len(x)==2614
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
    x=x.merge(h,on="basin",how="left",validate="many_to_one");x[trait+"_coverage"]=x[trait+"_n"]/x.native_species
x.to_csv(o/"integrated_panel.csv",index=False)
controls=["log_area","bio1","bio12","graph_far20","known_fraction","known_wet_fraction","static_reachable"]
def fit(d,y,term):
    cols=[y,term]+controls+["region","block"];z=d[cols].dropna().copy();z=z[np.isfinite(z[[y,term]+controls]).all(axis=1)]
    rec={"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict()}
    if len(z)<60 or z.block.nunique()<12 or z[y].std()<1e-12 or z[term].std()<1e-12:return {**rec,"status":"INSUFFICIENT"}
    act=[k for k in controls if z[k].std()>1e-12];z["y"]=(z[y]-z[y].mean())/z[y].std();z["term"]=(z[term]-z[term].mean())/z[term].std()
    for k in act:z[k]=(z[k]-z[k].mean())/z[k].std()
    fm="y ~ term + "+" + ".join(act)+" + C(region)"
    mod=smf.ols(fm,data=z)
    if len(z)<5*mod.exog.shape[1] or np.linalg.matrix_rank(mod.exog)<mod.exog.shape[1]:return {**rec,"status":"INSUFFICIENT_DESIGN"}
    fit=mod.fit(cov_type="cluster",cov_kwds={"groups":z.block,"use_correction":True,"df_correction":True},use_t=True);ci=fit.conf_int().loc["term"]
    return {**rec,"status":"FIT","beta":float(fit.params.term),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues.term)}
res=[]
for panel,sel in [("strict",x.rule.eq("state")&x.tier.eq("eligible")),("asym",x.rule.eq("asym")&x.tier.eq("eligible")),("asym_matched",x.rule.eq("asym")&x.tier.eq("eligible")&x.basin.isin(x.loc[x.rule.eq("state")&x.tier.eq("eligible"),"basin"]))]:
    for response in ["log_native_species","migration_centered","stream_centered"]:
        d=x[sel&~x.prior_gauge_frame].copy()
        if response!="log_native_species":
            t=response.split("_")[0];d=d[d[t+"_n"].ge(5)&d[t+"_coverage"].ge(.2)]
        for term in ["access_lower","access_upper","spatial_gain_lower","transition_gain_lower"]:
            res.append({"panel":panel,"response":response,"term":term,**fit(d,response,term)})
prim=[z for z in res if z["panel"]=="asym" and z["term"]=="access_lower" and z["status"]=="FIT"]
if prim:
    for z,pv in zip(prim,multipletests([z["p"] for z in prim],method="holm")[1]):z["holm_p"]=float(pv)
output={"new_wet_reach_months":int(((v.state<0)&v.asym.eq(1)).sum()),"eligible":g.groupby("rule").tier.value_counts().unstack(fill_value=0).to_dict(),"trait_support":{rule:{t:int((x.rule.eq(rule)&x.tier.eq("eligible")&x[t+"_n"].ge(5)&x[t+"_coverage"].ge(.2)).sum()) for t in ["migration","stream"]} for rule in ["asym","state"]},"models":res}
(o/"summary.json").write_text(json.dumps(output,indent=2,allow_nan=False));print("FISH_TRANSITION_MACRO "+json.dumps(output,allow_nan=False),flush=True)
