"""Exact request census, two-product agreement and conservative fusion."""
from pathlib import Path
import json
import numpy as np,pandas as pd
o=Path('jrc_states');o.mkdir(exist_ok=True)
p=pd.read_csv('corridor_frame/reach_months.csv');pts=pd.read_csv('corridor_frame/reach_points.csv')
req=p.merge(pts[['reach_id','tile']].drop_duplicates(),on='reach_id')
fs=list(Path('jrc_shards').glob('**/observations.csv'));ls=list(Path('jrc_shards').glob('**/ledger.json'));assert len(fs)==len(ls)==32
v=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
l=pd.DataFrame([r for f in ls for r in json.loads(f.read_text())]);assert not l.duplicated(['tile','month']).any()
assert set(map(tuple,l[['tile','month']].to_numpy()))==set(map(tuple,req[['tile','month']].drop_duplicates().to_numpy()))
assert not v.duplicated(['reach_id','tile','month']).any()
assert len(v.merge(req,on=['reach_id','tile','month']))==len(v)
assert ((v.wet<=v.valid)&(v.valid<=v.total)&(v.wet>=0)).all()
r=req.groupby(['reach_id','month']).tile.nunique().rename('expected_tiles').reset_index()
g=v.groupby(['reach_id','month']).agg(total=('total','sum'),valid=('valid','sum'),wet=('wet','sum'),tiles=('tile','nunique')).reset_index()
r=r.merge(g,on=['reach_id','month'],how='left',validate='one_to_one')
r[['total','valid','wet','tiles']]=r[['total','valid','wet','tiles']].fillna(0).astype(int)
r['state']=np.where(r.wet.gt(0),1,np.where(r.tiles.eq(r.expected_tiles)&r.total.gt(0)&r.valid.ge(.8*r.total),0,-1))
old=pd.read_csv('corridor_states/reach_states.csv')[['reach_id','month','state']]
q=old.merge(r,on=['reach_id','month'],validate='one_to_one',suffixes=('_glad','_jrc'));assert len(q)==len(p)==len(old)
a=q.state_glad;b=q.state_jrc
q['state']=np.where(a.eq(-1),b,np.where(b.eq(-1)|a.eq(b),a,-1))
q['glad_missing_recovered']=a.eq(-1)&b.ge(0)
q['conflict']=a.ge(0)&b.ge(0)&a.ne(b)
q.to_csv(o/'reach_states.csv',index=False);r.to_csv(o/'jrc_only.csv',index=False);l.to_csv(o/'file_ledger.csv',index=False)
def counts(x):return {str(k):int(z) for k,z in x.value_counts().items()}
c=q.groupby(['state_glad','state_jrc']).size()
z=dict(rows=len(q),files=counts(l.status),glad=counts(a),jrc=counts(b),fused=counts(q.state),recovered=int(q.glad_missing_recovered.sum()),conflicts=int(q.conflict.sum()),agreement={str(k):int(v) for k,v in c.items()},joint_known=int((a.ge(0)&b.ge(0)).sum()))
(o/'summary.json').write_text(json.dumps(z,indent=2));print('JRC_FUSION '+json.dumps(z),flush=True)
assert l.status.eq('OK').any() and q.state_jrc.ge(0).any()
