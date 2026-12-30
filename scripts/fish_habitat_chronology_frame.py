"""Outcome-blind, area-weighted 0.01-degree water-cell draws over RiverATLAS-qualified basins."""
import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
o=Path("chronology_frame");o.mkdir(exist_ok=True)
a=pd.read_csv("water_network/network_integrated_panel.csv",usecols=["basin","region","block"]);assert len(a)==2530 and a.basin.is_unique
parts=pd.concat([pd.read_csv(p) for p in Path("water_shards").glob("**/parts.csv")],ignore_index=True)
assert len(parts)==3980 and parts.status.eq("OK").all() and not parts.duplicated(["basin","key"]).any()
lookup={p.name:p for p in Path("water_shards").glob("**/cells/*.npz")};assert len(lookup)==len(parts)
rows=[]
for basin,g in parts[parts.basin.isin(a.basin)].groupby("basin"):
    g=g.sort_values("key");ids=[];weights=[];keys=[]
    for v in g.itertuples():
        with np.load(lookup[v.cell_file],allow_pickle=False) as f:
            w=f["stable"]+f["dynamic"];u=f["ids"]
            ids.extend(u.tolist());weights.extend(w.tolist());keys.extend([v.key]*len(u))
    w=np.asarray(weights);assert w.sum()>0 and np.isfinite(w).all() and (w>0).all()
    rng=np.random.default_rng(int(hashlib.sha256(("habitat_chronology_v1:"+basin).encode()).hexdigest()[:16],16))
    for draw,j in enumerate(rng.choice(len(w),24,replace=True,p=w/w.sum())):
        cell=int(ids[j]);rows.append((basin,draw,keys[j],cell,(cell%36000)/100-180,(cell//36000)/100-90))
p=pd.DataFrame(rows,columns=["basin","draw","key","cell","xmin","ymin"])
assert len(p)==2530*24 and not p.duplicated(["basin","draw"]).any()
p=p.merge(a,on="basin",validate="many_to_one");p.to_csv(o/"draws.csv",index=False)
print("CHRONOLOGY_FRAME "+json.dumps({"basins":p.basin.nunique(),"draws":len(p),"tiles":p.key.nunique(),"regions":p.drop_duplicates("basin").region.value_counts().to_dict()}),flush=True)
