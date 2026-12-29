"""Reuse verified JRC observations. Expand basin coverage tiers without reclassifying missing pixels."""
import json
from pathlib import Path
import numpy as np,pandas as pd
o=Path("monthly_river");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
old=Path("monthly_original")
v=pd.read_csv(old/"observed_reach_months.csv",usecols=["basin","node","month","state"])
assert len(v)==2275056 and (v.state>=0).sum()==1481557 and np.isin(v.state,[-1,0,1]).all()
assert not v.duplicated(["basin","node","month"]).any()
m=json.loads(Path("river_agent/landscapes/manifest.json").read_text());assert len(m["landscapes"])==1307
groups={k:g for k,g in v.groupby("basin",sort=False)}
months=[f"{y}_{k:02}" for y in [2022,2023,2024] for k in range(1,13)]
rows=[];selected=[]
for item in m["landscapes"]:
    basin=item["basin"]
    with np.load(Path("river_agent/landscapes")/item["file"],allow_pickle=False) as z:
        ids=z["ids"];edges=z["edges"];length=z["edge_km"];stable=z["stable"];dynamic=z["dynamic"]
    s=groups[basin].pivot(index="month",columns="node",values="state").reindex(index=months,columns=np.arange(len(ids))).fillna(-1).to_numpy(np.int8)
    known=s>=0;wet=s==1;dry=s==0;changing=wet.any(0)&dry.any(0)
    cov=float(known.mean());mincov=float(known.mean(1).min());base=changing.sum()>=5 and wet.any(0).sum()>=10 and wet[0].any()
    tier="excluded"
    if base and cov>=.8 and mincov>=.5:tier="strict"
    elif base and cov>=.65 and mincov>=.25:tier="moderate"
    elif base and cov>=.55 and mincov>=.10:tier="exploratory"
    rec={"basin":basin,"region":item["region"],"nodes":len(ids),"known_fraction":cov,"min_month_coverage":mincov,"changing_nodes":int(changing.sum()),"known_wet_fraction":float(wet.sum()/max(known.sum(),1)),"wet_dry_switch_rate":float(((s[1:]!=s[:-1])&(known[1:]&known[:-1])).sum()/max((known[1:]&known[:-1]).sum(),1)),"tier":tier,"eligible":tier!="excluded"}
    rows.append(rec)
    if rec["eligible"]:
        name=item["file"];np.savez_compressed(d/name,ids=ids,edges=edges,edge_km=length,states=s,stable=stable,dynamic=dynamic)
        selected.append({**item,**rec})
c=pd.DataFrame(rows);assert (c.tier=="strict").sum()==41
c.to_csv(o/"coverage.csv",index=False)
(d/"manifest.json").write_text(json.dumps({"scope":"Same verified JRC reach-month states; strict, moderate and exploratory coverage tiers. No missing-state imputation.","landscapes":selected},indent=2))
summary={"basins":len(rows),"tier_counts":c.tier.value_counts().to_dict(),"regions":c[c.eligible].region.value_counts().to_dict(),"eligible":len(selected)}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("MATCHED_MONTHLY_COVERAGE "+json.dumps(summary),flush=True)
