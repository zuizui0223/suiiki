"""Exploratory compact donor decomposition on frozen matched risk panel."""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
o=Path('donor_compact');o.mkdir(exist_ok=True)
v=pd.read_csv('donor_result/risk_panel.csv',dtype={'series':str})
v['present']=v.donor_count.gt(0).astype(int)
v['log_geo']=np.log1p(v.nearest_geo);v['log_net']=np.log1p(v.nearest_net)
v['repeat_donors']=np.log1p(v.donor_count)
for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
base=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wet0','wet_change','wetrange0','wetrange_change','switch0','switch_change','known0','known_change','root_wet','root_known','surveyed_nodes']
obs=base+['present']
geom=obs+['repeat_donors','log_geo','log_net','donor_initial_wet','donor_wet','donor_known']
dyn=geom+['g_4_lower_0_end','g_4_upper_0_end']
null=dyn+['neutral_4_ever','neutral_4_root']
models={'water':base,'presence':obs,'static':geom,'dynamic':dyn,'neutral':null,'boids':null+['actual_4_ever','actual_4_root','actual_4_niche'],'reverse':null+['reverse_4_ever','reverse_4_root','reverse_4_niche']}
comparisons=[('presence','water'),('static','presence'),('dynamic','static'),('neutral','dynamic'),('boids','neutral'),('boids','dynamic'),('boids','reverse'),('boids','water')]
def ci(x):
    if len(x)<10:return [None,None]
    return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
def resid(X,g1,g2):
    a=X.astype(float).copy()
    for _ in range(2000):
        old=a.copy();a-=a.groupby(g1).transform('mean');a-=a.groupby(g2).transform('mean')
        if np.max(np.abs((a-old).to_numpy()))<1e-9:return a
    raise ValueError('residualization')
res=[];assoc=[]
for mode,z in v.groupby('mode'):
    z=z.sort_values(['pair','species_name']).reset_index(drop=True);y=z.y.to_numpy()
    for region,a in [('ALL',z)]+list(z.groupby('region')):
        a=a[a.groupby('pair').present.transform('nunique').gt(1)].reset_index(drop=True)
        rec=dict(mode=mode,region=region,n=len(a),pairs=a.pair.nunique(),blocks=a.river_block.nunique(),species=a.species_name.nunique())
        if len(a)<100 or a.river_block.nunique()<10:assoc.append(dict(**rec,status='INSUFFICIENT'));continue
        X=resid(a[['y','present','history_freq','years_since']],a.pair,a.species_name)
        xx=X.drop(columns='y');xx=xx.loc[:,xx.std()>1e-10]
        if 'present' not in xx or np.linalg.matrix_rank(xx)<xx.shape[1]:assoc.append(dict(**rec,status='COLLINEAR'));continue
        f=sm.OLS(X.y,xx).fit(cov_type='cluster',cov_kwds={'groups':np.column_stack([pd.factorize(a.river_block)[0],pd.factorize(a.species_name)[0]])})
        assoc.append(dict(**rec,status='FIT',beta=float(f.params['present']),ci95=[float(x) if np.isfinite(x) else None for x in f.conf_int().loc['present']]))
    def fit(tr,te):
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
    def score(ix,pr,split,region,block):
        e=pd.DataFrame({m:(y[ix]-p)**2 for m,p in pr.items()});g=z.iloc[ix][block].astype(str).reset_index(drop=True);by=e.groupby(g).mean()
        for m,b in comparisons:
            x=(by[b]-by[m]).to_numpy();res.append(dict(mode=mode,split=split,region=region,blocks=len(x),n=len(ix),candidate=m,reference=b,gain=float(x.mean()),ci95=ci(x),brier=float(e[m].mean()),baseline_brier=float(e[b].mean())))
    for block in ['river_block','source','species_name']:
        if z[block].nunique()<5:continue
        pp={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z[block]):
            for m,p in fit(tr,te).items():pp[m][te]=p
        score(np.arange(len(z)),pp,block,'ALL',block)
    for region in z.region.unique():
        mask=z.region.eq(region);tr=np.flatnonzero(~mask&~z.river_block.isin(z.loc[mask,'river_block'])&~z.source.isin(z.loc[mask,'source']));te=np.flatnonzero(mask)
        if len(tr)<100 or len(te)<20:continue
        score(te,fit(tr,te),'realm',region,'river_block')
s=dict(association=assoc,predictions=res,note='Exploratory follow-up after full donor model; no fresh test dataset. Donor observation is not true occupancy absence; association not causal.')
(o/'summary.json').write_text(json.dumps(s,indent=2,allow_nan=False,default=lambda x:x.item()))
print('DONOR_COMPACT '+json.dumps(dict(association=assoc,predictions=[x for x in res if x['region']=='ALL' and x['split']=='river_block' or x['candidate']=='presence' and x['reference']=='water']),default=lambda x:x.item()),flush=True)
