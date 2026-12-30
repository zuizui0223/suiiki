"""Matched support, out-of-block evaluation; no outcome-guided movement calibration."""
from pathlib import Path
import json
from collections import Counter
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
o=Path('donor_result');o.mkdir(exist_ok=True)
p=Path('donor_shards');fs=list(p.glob('risk_*.csv'));assert len(fs)==8
def read(f):
    try:return pd.read_csv(f,dtype={'series':str})
    except pd.errors.EmptyDataError:return pd.DataFrame()
v=pd.concat([read(f) for f in fs],ignore_index=True);a=pd.concat([read(f) for f in p.glob('audit_*.csv')],ignore_index=True)
assert not a.duplicated(['pair','mode']).any()
counts=Counter()
for f in p.glob('count_*.json'):counts.update(json.loads(f.read_text()))
audit=[]
for (mode,region),z in a.groupby(['mode','region']):
    audit.append(dict(mode=mode,region=region,pairs=len(z),risk=int(z.risk.sum()),coobserved_pairs=int((z.observed>0).sum()),mapped_pairs=int((z.mapped>0).sum()),mapped_risk=int(z.loc[z.mapped>0,'risk'].sum()),same_reach_observations=int(z.same_reach.sum())))
a.to_csv(o/'audit.csv',index=False)
res=[];coverage=[]
if not v.empty:
    assert not v.duplicated(['pair','mode','species_name']).any()
    assert set(v['pair'])<=set(a.loc[a.mapped>0,'pair'])
    v.to_csv(o/'risk_panel.csv',index=False)
    for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
    w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wet0','wet_change','wetrange0','wetrange_change','switch0','switch_change','known0','known_change','root_wet','root_known']
    generic=w+['static0','static_change','global_access0','global_access_change','global_upper0','global_upper_change']
    donor=generic+['donor_count','surveyed_nodes','donor_site_count','nearest_geo','nearest_net','donor_initial_wet','donor_wet','donor_known']
    dyn=donor+[k for k in v if k.startswith('g_')]
    neutral=dyn+[k for k in v if k.startswith('neutral_')]
    models={'water':w,'generic_graph':generic,'donor_static':donor,'donor_dynamic':dyn,'neutral_exact':neutral,'boids':neutral+[k for k in v if k.startswith('actual_')],'boids_reverse':neutral+[k for k in v if k.startswith('reverse_')]}
    comparisons=[('generic_graph','water'),('donor_static','generic_graph'),('donor_dynamic','donor_static'),('neutral_exact','donor_dynamic'),('boids','neutral_exact'),('boids','donor_dynamic'),('boids','generic_graph'),('boids','water'),('boids','boids_reverse')]
    cols=list(dict.fromkeys(c for m in models.values() for c in m));assert np.isfinite(v[cols]).all().all()
    def ci(x):
        if len(x)<10:return [None,None]
        return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
    for mode in ['annual','recent']:
      for scope in ['all','positive_donor']:
        z=v[v['mode'].eq(mode)&(v.donor_count.gt(0) if scope=='positive_donor' else True)].sort_values(['pair','species_name']).reset_index(drop=True)
        y=z.y.to_numpy()
        for region,t in [('ALL',z)]+list(z.groupby('region')):
            coverage.append(dict(mode=mode,scope=scope,region=region,n=len(t),events=int(t.y.sum()),pairs=t.pair.nunique(),species=t.species_name.nunique(),blocks=t.river_block.nunique(),projects=t.source.nunique(),positive_donors=int(t.donor_count.gt(0).sum()),detected_with_donor=int(t.loc[t.donor_count.gt(0),'y'].sum())))
        if len(z)<100 or z.river_block.nunique()<5 or len(np.unique(y))<2:continue
        def fit(tr,te):
            return {m:make_pipeline(StandardScaler(),LogisticRegression(C=0.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
        def score(ix,pr,split,region,block):
            e=pd.DataFrame({m:(y[ix]-p)**2 for m,p in pr.items()})
            g=z.iloc[ix][block].astype(str).reset_index(drop=True);by=e.groupby(g).mean()
            # Community expected fraction of historically detected species reappearing.
            e2=pd.DataFrame(pr);e2['y']=y[ix];e2['pair']=z.iloc[ix].pair.to_numpy();e2['block']=g
            q=e2.groupby(['block','pair']).mean()
            comm=pd.DataFrame({m:(q.y-q[m])**2 for m in pr});bc=comm.groupby(level=0).mean()
            for m,b in comparisons:
                x=(by[b]-by[m]).to_numpy();xc=(bc[b]-bc[m]).to_numpy()
                res.append(dict(mode=mode,scope=scope,region=region,split=split,n=len(ix),blocks=len(x),candidate=m,reference=b,gain=float(x.mean()),ci95=ci(x),brier=float(e[m].mean()),baseline_brier=float(e[b].mean()),community_gain=float(xc.mean()),community_ci95=ci(xc),community_rmse=float(np.sqrt(comm[m].mean())),baseline_community_rmse=float(np.sqrt(comm[b].mean()))))
        for block in ['river_block','source','species_name']:
            if z[block].nunique()<5:continue
            pp={m:np.full(len(z),np.nan) for m in models};ok=True
            for tr,te in GroupKFold(5).split(z,y,z[block]):
                assert not set(z.iloc[tr][block])&set(z.iloc[te][block])
                if len(np.unique(y[tr]))<2:ok=False;break
                for m,pred in fit(tr,te).items():pp[m][te]=pred
            if not ok:continue
            score(np.arange(len(z)),pp,block,'ALL',block)
            if block=='river_block':
                for region in sorted(z.region.unique()):
                    ix=np.flatnonzero(z.region.eq(region));score(ix,{m:p[ix] for m,p in pp.items()},block,region,block)
        for region in z.region.unique():
            test=z.region.eq(region);train=~test&~z.river_block.isin(z.loc[test,'river_block'])&~z.source.isin(z.loc[test,'source'])
            tr=np.flatnonzero(train);te=np.flatnonzero(test)
            if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:continue
            score(te,fit(tr,te),'realm',region,'river_block')
summary=dict(counts=dict(counts),audit=audit,coverage=coverage,predictions=res,note='Annual source observed previous same quarter, recent source observed two quarters before outcome, both before final preceding-quarter exposure. No continuous coverage of gap: donor persistence is assumed for simulation, not observed. Distinct reach only; no positive donor is not true absence. Risk set is previously detected target species absent at preceding annual survey. Community fraction is restricted to supported risk pool. Fixed C=0.1. River blocks are existing network partitions. Species holdout is not a community-level validation because species within target pairs can be split. Reverse also changes final month.')
(o/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False,default=lambda x:x.item()))
pd.DataFrame(res).to_csv(o/'prediction.csv',index=False)
print('DONOR_RESULT '+json.dumps(dict(counts=dict(counts),audit=audit,coverage=coverage,predictions=[x for x in res if x['scope']=='all' and ((x['split']=='river_block' and x['region']=='ALL') or (x['candidate']=='boids' and x['reference'] in ['donor_dynamic','generic_graph'] and x['split'] in ['river_block','realm']))]),default=lambda x:x.item()),flush=True)
