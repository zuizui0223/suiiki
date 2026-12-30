"""Pre-outcome follow-up: conditional association of donor/path/agent features.

No claim of causal migration. All controls and gates fixed prior to expanded macro results.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
o=Path('corridor_mechanism');o.mkdir(exist_ok=True)
v=pd.read_csv('corridor_results/risk_panel.csv',dtype={'river_block':str,'series':str})
a=pd.read_csv('corridor_results/coverage.csv',dtype={'river_block':str})
assert not a.pairid.duplicated().any() and not v.duplicated(['pairid','species_name']).any()
# Merge block partitions if ANY of their eligible corridors share a reach.
parent={x:x for x in a.river_block.unique()}
def find(x):
    while parent[x]!=x:
        parent[x]=parent[parent[x]];x=parent[x]
    return x
def join(a,b):
    a,b=find(a),find(b)
    if a!=b:parent[max(a,b)]=min(a,b)
seen={}
for r in a[a.eligible].itertuples(index=False):
    for n in map(int,r.nodes.split(';')):
        if n in seen:join(r.river_block,seen[n])
        else:seen[n]=r.river_block
cluster={k:find(k) for k in parent}
v['cluster']=v.river_block.map(cluster);assert v.cluster.notna().all()
v['log_donor_count']=np.log1p(v.donor_count);v['log_nearest_net']=np.log1p(v.nearest_net);v['log_nearest_geo']=np.log1p(v.nearest_geo)
history=['history_freq','years_since']
source_geometry=history+['log_donor_count','log_nearest_geo','log_nearest_net','donor_wet','donor_known']
graph=['g_4_lower_0_end','g_4_lower_1_end','g_4_upper_0_end']
neutral=['neutral_4_ever','neutral_4_root']
specs=[
    ('source_presence','present',history,False),
    ('continuous_path','g_4_lower_0_end',source_geometry,True),
    ('reactivating_path','g_4_lower_1_end',source_geometry,True),
    ('upper_path','g_4_upper_0_end',source_geometry,True),
    ('agent_arrival','actual_4_ever',source_geometry+graph+neutral,True),
    ('agent_niche','actual_4_niche',source_geometry+graph+neutral+['actual_4_ever'],True),
]
def residualize(X,g,h):
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import lsmr
    gi,gu=pd.factorize(g);hi,hu=pd.factorize(h);n=len(X)
    D=csr_matrix((np.ones(2*n),(np.r_[np.arange(n),np.arange(n)],np.r_[gi,hi+len(gu)])),shape=(n,len(gu)+len(hu)))
    out={}
    for col in X:
        y=X[col].to_numpy(float);coef=lsmr(D,y,atol=1e-12,btol=1e-12,maxiter=10000)[0]
        out[col]=y-D@coef
    a=pd.DataFrame(out,index=X.index)
    err=max(float(a.groupby(g).mean().abs().max().max()),float(a.groupby(h).mean().abs().max().max()))
    if err>1e-7:raise ValueError(f'two-way residualization orthogonality error {err}')
    return a
results=[]
for mode,base in v.groupby('mode'):
  scopes=[('ALL',base),('FRESH_BLOCK',base[base.fresh_block])]
  scopes+=list(base.groupby('region'))
  for region,z in scopes:
    for label,feature,ctrl,positive in specs:
        q=z[z.present.eq(1)] if positive else z
        # Retain only survey pairs with within-pair feature variation.
        q=q[q.groupby('pairid')[feature].transform('nunique')>1].reset_index(drop=True)
        rec=dict(mode=mode,region=region,feature=label,exposure=feature,n=len(q),pairs=q.pairid.nunique(),species=q.species_name.nunique(),river_blocks=q.river_block.nunique(),independent_corridor_clusters=q.cluster.nunique(),events=int(q.y.sum()))
        if len(q)<100 or q.cluster.nunique()<10 or q.species_name.nunique()<10 or q.y.nunique()<2:
            results.append(dict(**rec,status='INSUFFICIENT'));continue
        cols=list(dict.fromkeys([feature,*ctrl]))
        # The primary features are probabilities or indicator; preserve units. Niche score is per log-score unit.
        X=residualize(q[['y',*cols]],q.pairid,q.species_name)
        xx=X.drop(columns='y');xx=xx.loc[:,xx.std()>1e-10]
        if feature not in xx or np.linalg.matrix_rank(xx.to_numpy())<xx.shape[1]:
            results.append(dict(**rec,status='COLLINEAR'));continue
        f=sm.OLS(X.y,xx).fit(cov_type='cluster',cov_kwds={'groups':np.column_stack([pd.factorize(q.cluster)[0],pd.factorize(q.species_name)[0]]),'use_correction':True})
        beta=float(f.params[feature]);lim=[float(x) if np.isfinite(x) else None for x in f.conf_int().loc[feature]]
        results.append(dict(**rec,status='FIT',beta=beta,ci95=lim))
summary=dict(rows=len(v),river_blocks=v.river_block.nunique(),merged_corridor_clusters=v.cluster.nunique(),results=results,note='Prespecified after small old-panel results, before expanded continuous macro results. Pair and species fixed effects; corridor-overlap merged block and species cluster covariance. Path and boids contrasts restricted to observed positive donor. Association does not establish recolonization or causal movement. Fresh blocks relative to old 1430-pair analysis only.')
(o/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False,default=lambda x:x.item()))
pd.DataFrame(results).to_csv(o/'association.csv',index=False)
print('CORRIDOR_MECHANISM '+json.dumps(summary,default=lambda x:x.item()),flush=True)
