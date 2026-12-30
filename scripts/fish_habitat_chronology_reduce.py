"""Direct 36-month sampled area-time and ordering metrics; freeze coverage before richness."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import load_panel,complete,fit,cv,safe,C,Y,A
o=Path("chronology_results");o.mkdir(exist_ok=True)
p=pd.read_csv("chronology_frame/draws.csv")
files=list(Path("chronology_shards").glob("**/monthly.csv"))
if not files:raise RuntimeError("No monthly states; diagnose ledger, not infer continuity")
s=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert not s.duplicated(["basin","draw","month"]).any() and s.state.isin([0,1,2,255]).all()
assert set(zip(s.basin,s.draw))<=set(zip(p.basin,p.draw))
months=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
s["wet"]=s.state.map({1:0.,2:1.})
a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months)
def lagphi(v,k):
    x,y=v[:-k],v[k:];ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<(20 if k==1 else 14):return np.nan
    x,y=x[ok],y[ok]
    if x.std()==0 or y.std()==0:return np.nan
    return float(np.corrcoef(x,y)[0,1])
rows=[];ex={}
for basin,g in a.groupby(level=0):
    v=g.to_numpy();ok=np.isfinite(v).sum(axis=1)>=30;v=v[ok];n=len(v)
    if n<18:ex["draw_coverage"]=ex.get("draw_coverage",0)+1;continue
    if np.min(np.isfinite(v).mean(axis=0))<.75:ex["month_coverage"]=ex.get("month_coverage",0)+1;continue
    rates=np.nanmean(v,axis=1)
    lag1=np.array([lagphi(x,1) for x in v]);lag12=np.array([lagphi(x,12) for x in v])
    # Constant-wet/dry pixels are relevant to area but not estimable autocorrelation.
    both=np.isfinite(lag1)&np.isfinite(lag12)
    rows.append({"basin":basin,"qualified_draws":n,"monthly_mean_fraction":float(np.nanmean(np.nanmean(v,axis=0))),"monthly_extent_fraction":float((rates>0).mean()),"monthly_persistent_fraction":float((rates>=.9).mean()),"ordering_draws":int(both.sum()),"regularity":float(lag12[both].mean()) if both.sum()>=6 else np.nan,"continuity":float(lag1[both].mean()) if both.sum()>=6 else np.nan,"variable_draw_share":float(((rates>0)&(rates<1)).mean()),"within_pixel_variance":float(np.nanmean(rates*(1-rates)))})
m=pd.DataFrame(rows,columns=["basin","qualified_draws","monthly_mean_fraction","monthly_extent_fraction","monthly_persistent_fraction","ordering_draws","regularity","continuity","variable_draw_share","within_pixel_variance"])
m.to_csv(o/"sampled_metrics.csv",index=False)
summary={"scope":"2022–2024 fixed area-weighted draws from long-term detected water; sample-estimated calendar month amounts; missing data not dry; 18 of 24 draws each >=30 months, each month >=75% observed, >=6 same variable draws with both lag correlations. Lag12 recurrence of monthly wet/dry states and lag1 continuity, not causal, current graph isolation long-term.","target_basins":int(p.basin.nunique()),"sample_records":len(s),"observed_states":int(s.wet.notna().sum()),"amount_qualified":len(m),"ordering_qualified":int(m.regularity.notna().sum()),"excluded":ex}
if len(m):
    z=load_panel().merge(m,on="basin",validate="one_to_one")
    for k,v in [("extent","monthly_extent_fraction"),("mean_amount","monthly_mean_fraction"),("persistent_amount","monthly_persistent_fraction")]:
        z["long_"+k]=z[k];z[k]=z.long_extent+np.log(z[v].where(z[v]>0))
    z["recurrence"]=z.regularity
    # Equal-period sample area terms, not a combination of long-term and recent area summaries.
    full=A+["recurrence","continuity","graph_far20","straight_far20"]
    control=C+["within_pixel_variance","variable_draw_share"]
    z=complete(z,[Y]+control+full)
    z.to_csv(o/"direct_common_panel.csv",index=False)
    summary.update(common_basins=len(z),common_regions=z.region.value_counts().to_dict(),blocks=int(z.block.nunique()))
    spec={"extent":["extent"],"mean":["mean_amount"],"persistent":["persistent_amount"],"three":A,"full":full,"without_persistent":[k for k in full if k!="persistent_amount"],"without_recurrence":[k for k in full if k!="recurrence"],"without_graph":[k for k in full if k!="graph_far20"],"without_graph_and_straight":[k for k in full if k not in ["graph_far20","straight_far20"]]}
    summary["fits"]={}
    for group in ["region","block_region"]:
        h=z if group=="region" else z[z.groupby(group)[group].transform("size")>=3]
        f={k:fit(h,v,control,group) for k,v in spec.items() if not k.startswith("without")}
        if f["full"]["status"]=="FIT":
            keys=["persistent_amount","recurrence","continuity","graph_far20"]
            for k,pv in zip(keys,multipletests([f["full"]["terms"][k]["p"] for k in keys],method="holm")[1]):f["full"]["terms"][k]["holm_p"]=float(pv)
        summary["fits"][group]=f
    summary["regional"]={str(k):fit(g,full,control,None) for k,g in z.groupby("region")}
    if len(z)>=100 and z.block.nunique()>=15:summary["cv"]=cv(z,spec,control)
summary=safe(summary);(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False));print("CHRONOLOGY_RESULTS "+json.dumps(summary,allow_nan=False),flush=True)
