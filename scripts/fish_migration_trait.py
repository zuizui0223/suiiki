"""Species-level annual disappearance and FishBase documented freshwater migration categories."""
from pathlib import Path
import json,zipfile
import numpy as np,pandas as pd,statsmodels.api as sm
from rivfishtime_frame import readcsv,prepare
o=Path("migration_trait");o.mkdir(exist_ok=True)
d=pd.read_csv("graph_mechanism/paired.csv",dtype={"series":str})
t=pd.read_parquet("fishbase_extension/species.parquet")
names={k.lower():k for k in t.columns}
assert {"genus","species","anacat","migratref"}<=set(names)
t=t.rename(columns={names[k]:k for k in ["genus","species","anacat","migratref"]})
t["species_name"]=(t.genus.fillna("").astype(str).str.strip()+" "+t.species.fillna("").astype(str).str.strip()).str.lower()
t=t[t.anacat.isin(["non-migratory","potamodromous"])].copy()
ambig=t.groupby("species_name").anacat.nunique();t=t[~t.species_name.isin(ambig[ambig.gt(1)].index)]
t["migratory"]=t.anacat.eq("potamodromous").astype(int)
t["referenced"]=pd.to_numeric(t.migratref,errors="coerce").gt(0)
t=t.groupby("species_name").agg(migratory=("migratory","first"),referenced=("referenced","max"))
p=Path("historical_frame/source")
with zipfile.ZipFile(p/"RivFishTIME_SurveyTable.csv.zip") as z:
    n=[k for k in z.namelist() if Path(k).name.lower()=="rivfishtime_surveytable.csv"];assert len(n)==1
    a,_=readcsv(z.read(n[0]))
b,_=readcsv((p/"RivFishTIME_TimeseriesTable.csv").read_bytes());md,ev,receipt=prepare(a,b)
rows=[];total=0;matched=0;allnames=set()
for i,x in enumerate(d.itertuples(index=False)):
    p0=ev[(x.series,x.year-1,x.quarter)]["species"];p1=ev[(x.series,x.year,x.quarter)]["species"]
    assert len(p0)==x.n0 and len(p1)==x.n1 and len(p0-p1)==x.losses
    for sp in p0:
        total+=1;allnames.add(sp.lower())
        if sp.lower() not in t.index:continue
        tr=t.loc[sp.lower()];matched+=1
        rows.append({"pair":i,"species_name":sp.lower(),"river_block":x.river_block,"region":x.region,"loss":int(sp not in p1),"migratory":int(tr.migratory),"referenced":bool(tr.referenced),"decline":-x.delta_actual_lower_4_reach_final,"wet_decline":-x.delta_wetmean,"static_decline":-x.delta_static_lower_component,"known_change":x.delta_known,"baseline_access":x.actual_lower_4_reach_final_0})
v=pd.DataFrame(rows,columns=["pair","species_name","river_block","region","loss","migratory","referenced","decline","wet_decline","static_decline","known_change","baseline_access"]);v.to_csv(o/"species_loss_panel.csv",index=False)
results=[]
def residualize(X,group1,group2):
    q=X.copy().astype(float)
    for _ in range(2000):
        old=q.copy();q-=q.groupby(group1).transform("mean");q-=q.groupby(group2).transform("mean")
        if np.max(np.abs((q-old).to_numpy()))<1e-10:return q
    raise RuntimeError("Two-way residualization failed")
for scope,raw in [("all_categories",v),("referenced_only",v[v.referenced])]:
    for region,z in [("ALL",raw)]+list(raw.groupby("region")):
        z=z.dropna().copy()
        z=z[z.groupby("pair").migratory.transform("nunique").ge(2)].reset_index(drop=True)
        rec={"scope":scope,"region":region,"rows":len(z),"pairs":int(z.pair.nunique()),"species":int(z.species_name.nunique()),"river_blocks":int(z.river_block.nunique()),"migratory_rows":int(z.migratory.sum())}
        if len(z)<100 or z.river_block.nunique()<10 or z.species_name.nunique()<10:
            results.append({**rec,"status":"INSUFFICIENT"});continue
        cols=["decline","wet_decline","static_decline","known_change","baseline_access"]
        X=pd.DataFrame({k:z.migratory*(z[k]-z[k].mean())/max(z[k].std(),1e-12) for k in cols})
        X["y"]=z.loss
        u=residualize(X,z.pair,z.species_name)
        xx=u.drop(columns="y");yy=u.y
        if np.linalg.matrix_rank(xx.to_numpy())<len(cols):
            results.append({**rec,"status":"COLLINEAR"});continue
        grp=np.column_stack([pd.factorize(z.river_block)[0],pd.factorize(z.species_name)[0]])
        fit=sm.OLS(yy,xx).fit(cov_type="cluster",cov_kwds={"groups":grp,"use_correction":True})
        ci=fit.conf_int().loc["decline"].tolist();beta=float(fit.params["decline"])
        results.append({**rec,"status":"FIT","beta_migration_x_access_decline":beta,"ci95":[float(x) if np.isfinite(x) else None for x in ci]})
summary={"prior_species_records":total,"matched_records":matched,"prior_species":len(allnames),"matched_species":int(v.species_name.nunique()),"migration_category_counts":v.drop_duplicates("species_name").migratory.value_counts().to_dict(),"results":results,"interpretation":"Loss means absent from next survey, not verified death. Interaction of documented freshwater migration with access decline, adjusted for water, static fragmentation and coverage changes, pair and species fixed effects. Not direct swimming speed."}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("MIGRATION_TRAIT "+json.dumps(summary),flush=True)
