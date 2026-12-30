"""Paired GLAD/fused water comparison: exactly identical risk records and folds."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
o=Path('jrc_matched');o.mkdir(exist_ok=True)
def read(d):
    v=pd.read_csv(d+'/risk_panel.csv',dtype={'series':str,'river_block':str})
    assert not v.duplicated(['pairid','species_name']).any()
    return v.set_index(['pairid','species_name']).sort_index()
a=read('glad_results');b=read('fused_results')
keys=a.index.intersection(b.index);a=a.loc[keys].reset_index();b=b.loc[keys].reset_index()
for k in ['pairid','species_name','y','region','river_block','source','fresh_block','mode','present']:assert a[k].equals(b[k]),k
p=pd.read_csv('corridor_frame/donors.csv');nodes={k:set().union(*(set(map(int,x.split(';'))) for x in z.path)) for k,z in p.groupby('pairid')}
w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes']
for v in [a,b]:
    for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
generic=w+[k for k in a if k.startswith('generic_')]
static=generic+['present','donor_count','nearest_geo','nearest_net','donor_wet','donor_known']
dyn=static+['g_4_lower_0_end','g_4_upper_0_end','g_4_lower_1_end','g_12_lower_0_end','g_12_upper_0_end','g_12_lower_1_end']
neutral=dyn+['neutral_4_ever','neutral_4_root','neutral_12_ever','neutral_12_root']
arrival=neutral+['actual_4_ever','actual_4_root','actual_12_ever','actual_12_root']
models={'water':w,'presence':generic+['present'],'static':static,'dynamic':dyn,'neutral':neutral,'arrival':arrival,'boids':arrival+['actual_4_niche','actual_12_niche']}
comps=[('presence','water'),('static','presence'),('dynamic','static'),('neutral','dynamic'),('arrival','neutral'),('boids','arrival'),('boids','water')]
res=[];skip=[]
def ci(v):
    return np.quantile(np.random.default_rng(791).choice(v,size=(2000,len(v)),replace=True).mean(1),[.025,.975]).tolist() if len(v)>=10 else [None,None]
for mode in a['mode'].unique():
    idx=a['mode'].eq(mode);z=a[idx].reset_index(drop=True);zz=b[idx].reset_index(drop=True);y=z.y.to_numpy()
    def fit(tr,te):
        if not len(te):return None
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test};tr=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:return None
        return {f'{tag}_{m}':make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(v.iloc[tr][cols],y[tr]).predict_proba(v.iloc[te][cols])[:,1] for tag,v in [('glad',z),('fused',zz)] for m,cols in models.items()}
    def score(te,r,split,region):
        if r is None:skip.append(dict(mode=mode,split=split,region=region,n=len(te)));return
        er=pd.DataFrame({k:(y[te]-v)**2 for k,v in r.items()})
        g=er.groupby(z.iloc[te].river_block.reset_index(drop=True)).mean()
        for m,b0 in comps:
            x=(g['glad_'+b0]-g['glad_'+m]).to_numpy();xx=(g['fused_'+b0]-g['fused_'+m]).to_numpy();d=xx-x
            res.append(dict(mode=mode,split=split,region=region,n=len(te),blocks=len(x),candidate=m,reference=b0,glad_gain=float(x.mean()),glad_ci=ci(x),fused_gain=float(xx.mean()),fused_ci=ci(xx),increment_change=float(d.mean()),increment_change_ci=ci(d)))
        for m in models:
            x=(g['glad_'+m]-g['fused_'+m]).to_numpy()
            res.append(dict(mode=mode,split=split,region=region,n=len(te),blocks=len(x),candidate='fused_'+m,reference='glad_'+m,increment_change=float(x.mean()),increment_change_ci=ci(x)))
    if z.river_block.nunique()>=5:
        pr={f'{t}_{m}':np.full(len(z),np.nan) for t in ['glad','fused'] for m in models}
        for tr,te in GroupKFold(5).split(z,y,z.river_block):
            r=fit(tr,te)
            if r is not None:
                for k,v in r.items():pr[k][te]=v
        ix=np.flatnonzero(np.isfinite(pr['glad_water']))
        if len(ix):score(ix,{k:v[ix] for k,v in pr.items()},'river_block','ALL')
    for reg in z.region.unique():
        test=z.region.eq(reg);train=~test&~z.river_block.isin(z.loc[test,'river_block'])&~z.source.isin(z.loc[test,'source'])
        tr=np.flatnonzero(train);te=np.flatnonzero(test);score(te,fit(tr,te),'realm',reg)
    test=z.fresh_block.astype(bool);tr=np.flatnonzero(~test);te=np.flatnonzero(test)
    for split,t in [('fresh_block',tr),('fresh_block_project',tr[~z.iloc[tr].source.isin(z.iloc[te].source).to_numpy()])]:score(te,fit(t,te),split,'ALL')
pd.DataFrame(res).to_csv(o/'paired_predictions.csv',index=False)
s=dict(common_rows=len(a),by_mode=a['mode'].value_counts().to_dict(),results=res,skipped=skip,note='Same records and training/test splits for both products, overlap purged. Positive increment_change favors fusion. Post-outcome exploratory; fresh blocks relative to previous panel.')
(o/'summary.json').write_text(json.dumps(s,indent=2));print('JRC_MATCHED '+json.dumps(dict(common_rows=len(a),by_mode=s['by_mode'],skipped=skip,results=[r for r in res if r['region']=='ALL'])),flush=True)
