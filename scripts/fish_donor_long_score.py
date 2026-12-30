"""Frozen comparison on corridor coverage-qualified records, with overlapping paths purged."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
o=Path('corridor_results');o.mkdir(exist_ok=True)
def read(f):
    try:return pd.read_csv(f,dtype={'series':str,'river_block':str})
    except pd.errors.EmptyDataError:return pd.DataFrame()
fs=list(Path('corridor_sim').glob('risk_*.csv'));assert len(fs)==24
v=pd.concat([read(f) for f in fs],ignore_index=True)
a=pd.concat([read(f) for f in Path('corridor_sim').glob('audit_*.csv')],ignore_index=True)
assert not a.pairid.duplicated().any();assert not v.duplicated(['pairid','species_name']).any()
p=pd.read_csv('corridor_frame/pairs.csv');assert set(p.pairid)==set(a.pairid)
a.to_csv(o/'coverage.csv',index=False);v.to_csv(o/'risk_panel.csv',index=False)
cov=[]
for (mode,region),z in a.groupby(['mode','region']):
    t=z[z.eligible];cov.append(dict(mode=mode,region=region,pairs=len(z),eligible=len(t),risk=int(t.risk.sum()),positive=int(t.positive_risk.sum()),fresh=int(t.fresh_block.sum()),blocks=t.river_block.nunique()))
nodes={r.pairid:set(map(int,r.nodes.split(';'))) for r in a.itertuples(index=False)}
for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes']
generic=w+[k for k in v if k.startswith('generic_')]
obs=generic+['present']
static=obs+['donor_count','nearest_geo','nearest_net','donor_wet','donor_known']
dyn=static+['g_4_lower_0_end','g_4_upper_0_end','g_4_lower_1_end','g_12_lower_0_end','g_12_upper_0_end','g_12_lower_1_end']
neutral=dyn+['neutral_4_ever','neutral_4_root','neutral_12_ever','neutral_12_root']
models={'water':w,'generic':generic,'presence':obs,'static':static,'dynamic':dyn,'neutral':neutral,'boids':neutral+['actual_4_ever','actual_4_root','actual_4_niche','actual_12_ever','actual_12_root','actual_12_niche']}
comp=[('generic','water'),('presence','generic'),('presence','water'),('static','presence'),('dynamic','static'),('neutral','dynamic'),('boids','neutral'),('boids','dynamic'),('boids','water')]
res=[];skips=[]
def ci(x):
    if len(x)<10:return [None,None]
    return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
for mode,z in v.groupby('mode'):
    z=z.sort_values(['pairid','species_name']).reset_index(drop=True);y=z.y.to_numpy()
    assert np.isfinite(z[list(dict.fromkeys(c for f in models.values() for c in f))]).all().all()
    def purge(tr,te):
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test}
        keep=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        assert not (set().union(*(nodes[k] for k in z.iloc[keep].pairid.unique()))&test)
        return keep
    def fit(tr,te,split,region):
        tr=purge(tr,te)
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:
            skips.append(dict(mode=mode,split=split,region=region,ntrain=len(tr),ntest=len(te)));return None
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
    def score(ix,pr,split,region,block):
        e=pd.DataFrame({m:(y[ix]-p)**2 for m,p in pr.items()});g=z.iloc[ix][block].astype(str).reset_index(drop=True);by=e.groupby(g).mean()
        q=pd.DataFrame(pr);q['y']=y[ix];q['pairid']=z.iloc[ix].pairid.to_numpy();q['block']=g
        q=q.groupby(['block','pairid']).mean();ce=pd.DataFrame({m:(q.y-q[m])**2 for m in pr});cb=ce.groupby(level=0).mean()
        for m,b in comp:
            x=(by[b]-by[m]).to_numpy();xc=(cb[b]-cb[m]).to_numpy()
            res.append(dict(mode=mode,split=split,region=region,n=len(ix),blocks=len(x),candidate=m,reference=b,gain=float(x.mean()),ci95=ci(x),brier=float(e[m].mean()),baseline_brier=float(e[b].mean()),community_gain=float(xc.mean()),community_ci95=ci(xc),community_rmse=float(np.sqrt(ce[m].mean())),baseline_community_rmse=float(np.sqrt(ce[b].mean()))))
    for block in ['river_block','source']:
        if z[block].nunique()<5:continue
        pp={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z[block]):
            assert not set(z.iloc[tr][block])&set(z.iloc[te][block])
            r=fit(tr,te,block,'ALL')
            if r is not None:
                for m,p in r.items():pp[m][te]=p
        ix=np.flatnonzero(np.isfinite(pp['water']))
        if len(ix):
            score(ix,{m:p[ix] for m,p in pp.items()},block,'ALL',block)
            for region in z.region.unique():
                k=ix[z.iloc[ix].region.eq(region).to_numpy()]
                if len(k):score(k,{m:p[k] for m,p in pp.items()},block,region,block)
    for region in z.region.unique():
        test=z.region.eq(region);train=~test&~z.river_block.isin(z.loc[test,'river_block'])&~z.source.isin(z.loc[test,'source'])
        tr=np.flatnonzero(train);te=np.flatnonzero(test);r=fit(tr,te,'realm',region)
        if r is not None:score(te,r,'realm',region,'river_block')
    test=z.fresh_block.astype(bool);tr=np.flatnonzero(~test);te=np.flatnonzero(test)
    for split,t in [('fresh_block',tr),('fresh_block_project',tr[~z.iloc[tr].source.isin(z.iloc[te].source).to_numpy()])]:
        r=fit(t,te,split,'ALL')
        if r is not None:score(te,r,split,'ALL','river_block')
s=dict(coverage=cov,skips=skips,predictions=res,note='All training corridors overlapping any test reach removed; fresh blocks relative to historical 1430-pair panel, not guaranteed untouched in all prior work. Annual window 9 months and recent 3 months after source survey quarter. Coverage gate >=65% known overall, >=40% each month. Path corridors omit side branches; boids movement opportunities not calibrated; no observed donor does not imply true absence.')
(o/'summary.json').write_text(json.dumps(s,indent=2,allow_nan=False,default=lambda x:x.item()))
pd.DataFrame(res).to_csv(o/'predictions.csv',index=False)
print('CORRIDOR_RESULT '+json.dumps(dict(coverage=cov,skips=skips,predictions=[x for x in res if x['region']=='ALL' or (x['candidate'] in ['presence','boids'] and x['reference'] in ['water','dynamic'] and x['split']=='realm')]),default=lambda x:x.item()),flush=True)
