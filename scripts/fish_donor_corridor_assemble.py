"""Assemble expanded corridor requests with exact observed/unknown ledgers."""
from pathlib import Path
import json
import numpy as np,pandas as pd
o=Path('corridor_states');o.mkdir(exist_ok=True)
p=pd.read_csv('corridor_frame/requests.csv');expected=set(map(tuple,p[['tile','month']].drop_duplicates().to_numpy()))
fs=list(Path('corridor_shards').glob('**/observations.csv'));ls=list(Path('corridor_shards').glob('**/ledger.json'));assert len(fs)==len(ls)==48
v=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
l=pd.DataFrame([r for f in ls for r in json.loads(f.read_text())]);assert not l.duplicated(['tile','month']).any()
assert set(map(tuple,l[['tile','month']].to_numpy()))==expected
assert not v.duplicated(['reach_id','tile','month']).any()
assert len(v.merge(p,on=['reach_id','tile','month']))==len(v)
assert ((v.wet<=v.valid)&(v.valid<=v.total)&(v.wet>=0)).all()
r=p.groupby(['reach_id','month']).tile.nunique().rename('expected_tiles').reset_index()
g=v.groupby(['reach_id','month']).agg(total=('total','sum'),valid=('valid','sum'),wet=('wet','sum'),tiles=('tile','nunique')).reset_index()
r=r.merge(g,on=['reach_id','month'],how='left',validate='one_to_one')
r[['total','valid','wet','tiles']]=r[['total','valid','wet','tiles']].fillna(0).astype(int)
r['state']=np.where(r.wet.gt(0),1,np.where(r.tiles.eq(r.expected_tiles)&r.total.gt(0)&r.valid.ge(.8*r.total),0,-1))
old=pd.read_csv('corridor_frame/reused_states.csv');r=pd.concat([r,old],ignore_index=True);assert not r.duplicated(['reach_id','month']).any()
allr=pd.read_csv('corridor_frame/reach_months.csv');assert len(allr.merge(r,on=['reach_id','month']))==len(r)==len(allr)
r.to_csv(o/'reach_states.csv',index=False);l.to_csv(o/'file_ledger.csv',index=False)
s=dict(reach_months=len(r),states={str(k):int(v) for k,v in r.state.value_counts().items()},files=l.status.value_counts().to_dict(),new_rows=len(r)-len(old),reused=len(old))
(o/'summary.json').write_text(json.dumps(s,indent=2));print('CORRIDOR_WATER '+json.dumps(s),flush=True)
