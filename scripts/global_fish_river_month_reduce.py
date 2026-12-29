"""Assemble 36-month reach-level observed state proxies; preserve unknown and source failures."""
import json
from pathlib import Path
import numpy as np,pandas as pd
o=Path("monthly_river");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
p=pd.read_csv("monthly_points/points.csv")
m=json.loads(Path("river_agent/landscapes/manifest.json").read_text())
months=[f"{y}_{k:02}" for y in [2022,2023,2024] for k in range(1,13)]
files=list(Path("month_shards").glob("**/ledger.json"));assert len(files)==24
ledger=[v for f in files for v in json.loads(f.read_text())]
l=pd.DataFrame(ledger);assert not l.duplicated(["tile","month"]).any()
assert set(zip(l.tile,l.month))=={(t,k) for t in p.tile.unique() for k in months}
l.to_csv(o/"file_ledger.csv",index=False)
data=list(Path("month_shards").glob("**/*.csv"));assert data,"No monthly observations acquired"
v=pd.concat([pd.read_csv(f) for f in data],ignore_index=True)
assert not v.duplicated(["basin","node","tile","month"]).any()
assert (v.wet<=v.valid).all() and (v.valid<=v.total).all()
expected=p.groupby(["basin","node"]).tile.nunique().rename("expected_tiles").reset_index()
g=v.groupby(["basin","node","month"],as_index=False).agg(total=("total","sum"),valid=("valid","sum"),wet=("wet","sum"),tiles=("tile","nunique")).merge(expected,on=["basin","node"],validate="many_to_one")
g["state"]=-1
ok=(g.tiles==g.expected_tiles)&(g.valid>=.8*g.total)
g.loc[ok,"state"]=(g.loc[ok,"wet"]>0).astype(int)
g.to_csv(o/"observed_reach_months.csv",index=False)
rows=[];selected=[]
for item in m["landscapes"]:
    basin=item["basin"]
    with np.load(Path("river_agent/landscapes")/item["file"],allow_pickle=False) as z:
        ids=z["ids"];edges=z["edges"];length=z["edge_km"];stable=z["stable"];dynamic=z["dynamic"]
    s=g[g.basin.eq(basin)].pivot(index="month",columns="node",values="state").reindex(index=months,columns=np.arange(len(ids))).fillna(-1).to_numpy(np.int8)
    known=(s>=0);wet=(s==1);dry=(s==0)
    changing=wet.any(0)&dry.any(0)
    rec={"basin":basin,"region":item["region"],"nodes":len(ids),"known_fraction":float(known.mean()),"min_month_coverage":float(known.mean(1).min()),"changing_nodes":int(changing.sum()),"known_wet_fraction":float(wet.sum()/max(known.sum(),1))}
    eligible=(known.mean()>=.8 and known.mean(1).min()>=.5 and changing.sum()>=5 and wet.any(0).sum()>=10 and wet[0].any())
    rec["wet_dry_switch_rate"]=float(((s[1:]!=s[:-1])&(known[1:]&known[:-1])).sum()/max((known[1:]&known[:-1]).sum(),1))
    rec["eligible"]=bool(eligible);rows.append(rec)
    if eligible:
        name=item["file"];np.savez_compressed(d/name,ids=ids,edges=edges,edge_km=length,states=s,stable=stable,dynamic=dynamic)
        selected.append({**item,**rec})
pd.DataFrame(rows).to_csv(o/"coverage.csv",index=False)
(d/"manifest.json").write_text(json.dumps({"scope":"Observed JRC 2022–2024 monthly water detection proxy near reach centerlines; >=80% sampled pixel observations among all expected tiles, state -1 unknown, 0 no observed water, 1 detected water. Not full-reach passability.","landscapes":selected},indent=2)+"\n")
summary={"basins":len(rows),"eligible":len(selected),"files":len(l),"file_status":l.status.value_counts().to_dict(),"total_reach_months_expected":int(sum(x["nodes"] for x in rows)*36),"known_reach_months":int((g.state>=0).sum()),"regions":pd.DataFrame(selected).region.value_counts().to_dict() if selected else {}}
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print("MONTHLY_RIVER_COVERAGE "+json.dumps(summary),flush=True)
