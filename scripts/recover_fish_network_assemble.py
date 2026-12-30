"""Aggregate reach-month observations without treating missing water as dry."""
import argparse,json
pa=argparse.ArgumentParser();pa.add_argument("--partial",action="store_true");a=pa.parse_args()
from pathlib import Path
import pandas as pd,numpy as np
o=Path("network_states");o.mkdir(exist_ok=True)
p=pd.read_csv("network_frame/requests.csv");assert not p.duplicated().any()
files=list(Path("net_shards").glob("**/observations.csv"));ledgers=list(Path("net_shards").glob("**/ledger.json"));assert len(files)==len(ledgers)==(23 if a.partial else 39)
v=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
l=pd.DataFrame([r for f in ledgers for r in json.loads(f.read_text())])
assert not l.duplicated(["tile","month"]).any()
expected=set(map(tuple,p[["tile","month"]].drop_duplicates().to_numpy()))
seen=set(map(tuple,l[["tile","month"]].to_numpy()))
assert seen<=expected
missing=expected-seen
if a.partial:
    absent=set(sorted(p.tile.unique())[12::24])
    assert missing=={(t,m) for t,m in expected if t in absent}
    l=pd.concat([l,pd.DataFrame([{"tile":t,"month":m,"status":"NOT_ACQUIRED"} for t,m in sorted(missing)])],ignore_index=True)
else:assert not missing
assert set(map(tuple,l[["tile","month"]].to_numpy()))==expected
assert not v.duplicated(["reach_id","tile","month"]).any()
assert len(v.merge(p,on=["reach_id","tile","month"]))==len(v)
assert ((v.wet<=v.valid)&(v.valid<=v.total)&(v.wet>=0)).all()
r=p.groupby(["reach_id","month"]).tile.nunique().rename("expected_tiles").reset_index()
g=v.groupby(["reach_id","month"]).agg(total=("total","sum"),valid=("valid","sum"),wet=("wet","sum"),tiles=("tile","nunique")).reset_index()
r=r.merge(g,on=["reach_id","month"],how="left",validate="one_to_one")
r[["total","valid","wet","tiles"]]=r[["total","valid","wet","tiles"]].fillna(0).astype(int)
r["state"]=np.where(r.wet.gt(0),1,np.where(r.tiles.eq(r.expected_tiles)&r.total.gt(0)&r.valid.ge(.8*r.total),0,-1))
r.to_csv(o/"reach_states.csv",index=False);l.to_csv(o/"file_ledger.csv",index=False)
summary={"partial":a.partial,"unattempted_tile_months":len(missing),"reach_months":len(r),"states":{str(k):int(v) for k,v in r.state.value_counts().items()},"files":l.status.value_counts().to_dict()}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("NETWORK_WATER_ASSEMBLY "+json.dumps(summary),flush=True)
