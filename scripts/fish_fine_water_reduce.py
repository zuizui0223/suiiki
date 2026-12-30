"""Quantify observed within-reach water variation; not observed fish occupancy."""
from pathlib import Path
import json
import numpy as np,pandas as pd
o=Path('fine_results');o.mkdir(exist_ok=True)
p=pd.read_csv('corridor_frame/reach_points.csv');r=pd.read_csv('corridor_frame/requests.csv');fs=list(Path('fine_shards').glob('**/observations.csv'));ls=list(Path('fine_shards').glob('**/ledger.json'));assert len(fs)==len(ls)==8
v=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True);l=pd.DataFrame([z for f in ls for z in json.loads(f.read_text())])
assert not v.duplicated(['reach_id','month','tile']).any()
assert not l.duplicated(['tile','month']).any() and set(map(tuple,l[['tile','month']].to_numpy()))==set(map(tuple,r[['tile','month']].drop_duplicates().to_numpy()))
a=r.merge(v,on=['reach_id','month','tile'],how='left',validate='one_to_one').merge(p,on=['reach_id','tile'],validate='many_to_one')
a['state']=np.where(a.wet.gt(0),1,np.where(a.total.gt(0)&a.valid.ge(.8*a.total),0,-1))
co=pd.read_csv('coarse_states/reach_states.csv')[['reach_id','month','state']].rename(columns={'reach_id':'original_reach','state':'coarse_state'})
a=a.merge(co,on=['original_reach','month'],validate='many_to_one')
a.to_csv(o/'fine_point_month.csv',index=False)
rows=[]
for (pair,mo),z in a.groupby(['pairid','month']):
    z=z.sort_values('offset_m');st=z.state.to_numpy();off=z.offset_m.to_numpy()
    root=st[off==0];assert len(root)==1
    rows.append(dict(pairid=pair,month=mo,region=z.region.iloc[0],n=len(z),known=int((st>=0).sum()),wet=int((st==1).sum()),nonwater=int((st==0).sum()),coarse=int(z.coarse_state.iloc[0]),root=int(root[0]),mixed=bool((st==1).any()&(st==0).any()),nearby_wet_root_nonwater=bool(root[0]==0 and (st[off!=0]==1).any()),wet_nonwater_neighbors=int(((np.abs(np.diff(st))==1)&(st[:-1]>=0)&(st[1:]>=0)&(np.diff(off)==100)).sum())))
b=pd.DataFrame(rows);b.to_csv(o/'within_reach.csv',index=False)
res=[]
for reg,z in [('ALL',b),*b.groupby('region')]:
    k=z[z.known.ge(2)];res.append(dict(region=reg,pair_months=len(z),known_two=len(k),mixed=int(k.mixed.sum()),root_nonwater_nearby_wet=int(k.nearby_wet_root_nonwater.sum()),coarse_wet_with_nonwater=int((k.coarse.eq(1)&k.nonwater.gt(0)).sum()),coarse_nonwater_with_wet=int((k.coarse.eq(0)&k.wet.gt(0)).sum())))
s=dict(points=len(p),point_months=len(a),state_counts=a.state.value_counts().to_dict(),file_status=l.status.value_counts().to_dict(),results=res,note='100m points along snapped root reach, not continuous 100m polygons or individual occupancy; GLAD pixel non-detection is not actual drying. Coarse comparison uses fused product; cross-product and aggregation differences not separable here. Outcome-independent hash sampling, recent eligible panel only, side branches not included.')
(o/'summary.json').write_text(json.dumps(s,indent=2));print('FINE_RESULT '+json.dumps(s),flush=True)
