"""Freeze network/quarter exposures from repeated surveys, independent of fish turnover."""
import json
from pathlib import Path
import numpy as np,pandas as pd
o=Path("network_frame");o.mkdir(exist_ok=True)
m=json.loads(Path("station_network/networks/manifest.json").read_text());assert len(m["stations"])==2457
p=pd.read_csv("historical_frame/survey_pairs.csv",dtype={"series":str})
n=pd.DataFrame(m["stations"]);n.series=n.series.astype(str);assert n.series.is_unique
p=p.merge(n[n.nodes.ge(10)][["series","file","nodes","root_reach"]],on="series",validate="many_to_one")
p.to_csv(o/"survey_pairs.csv",index=False)
q={}
for z in p.itertuples(index=False):
    q.setdefault(z.file,set()).update([z.before0,z.before1])
rows=[(k,v) for k,values in sorted(q.items()) for v in sorted(values)]
quarters=pd.DataFrame(rows,columns=["network","quarter_months"]);quarters.to_csv(o/"network_quarters.csv",index=False)
points=pd.read_csv("station_network/reach_points.csv")
points=points[points.network.isin(q)].copy()
assert not points.duplicated(["network","node","point"]).any()
# Geometry may recur in local networks: one source pixel sample per reach and point.
assert points.groupby(["reach_id","point"])[["lon","lat"]].nunique().max().max()==1
u=points.drop_duplicates(["reach_id","point"])[["reach_id","point","lon","lat"]].copy()
def tile(x,y):
    a=int(np.floor(x/10)*10);b=int(np.ceil(y/10)*10);return f"{abs(b)}{'N' if b>=0 else 'S'}_{abs(a)}{'E' if a>=0 else 'W'}"
u["tile"]=[tile(x,y) for x,y in zip(u.lon,u.lat)];u.to_csv(o/"reach_points.csv",index=False)
reach_by_net=points.groupby("network").reach_id.unique().to_dict()
requests=set()
for net,qs in q.items():
    months={m for z in qs for m in z.split(";")}
    requests.update((int(r),month) for r in reach_by_net[net] for month in months)
req=pd.DataFrame(sorted(requests),columns=["reach_id","month"]).merge(u[["reach_id","tile"]].drop_duplicates(),on="reach_id")
req.to_csv(o/"requests.csv",index=False)
summary={"survey_pairs":len(p),"stations":p.series.nunique(),"networks":len(q),"network_quarters":len(quarters),"unique_reaches":u.reach_id.nunique(),"unique_reach_points":len(u),"reach_tile_months":len(req),"tile_months":len(req[["tile","month"]].drop_duplicates()),"tiles":req.tile.nunique()}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("HISTORICAL_NETWORK_FRAME "+json.dumps(summary),flush=True)
