"""Local potential-refuge scenario on actual donor corridors; sources NOT observed.
No response used in feature construction. Fixed radii and hypothetical displacement
scales; no claims that fishmove estimates monthly transition kernels.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
o=Path('local_refuge');o.mkdir(exist_ok=True)
p=pd.read_csv('corridor_frame/pairs.csv').set_index('pairid')
e=pd.read_csv('corridor_frame/donors.csv')
ll=pd.read_csv('corridor_frame/reach_lengths.csv').set_index('reach_id').length_km
s=pd.read_csv('corridor_states/reach_states.csv').set_index(['reach_id','month']).state
v=pd.read_csv('corridor_results/risk_panel.csv',dtype={'river_block':str,'series':str})
assert p.index.is_unique and s.index.is_unique and not v.duplicated(['pairid','species_name']).any()
radii=[1,5,10];scales=[.1,1.]
rows=[];nodes={}
def kernel(st,edges,km,sigma):
    n=len(st);wet=st==1
    ee=edges[wet[edges[:,0]]&wet[edges[:,1]]];ww=km[wet[edges[:,0]]&wet[edges[:,1]]]
    M=csr_matrix((np.r_[ww,ww],(np.r_[ee[:,0],ee[:,1]],np.r_[ee[:,1],ee[:,0]])),shape=(n,n))
    # Truncate at 4 sigma, then normalize possible movements including staying.
    D=dijkstra(M,directed=False,limit=4*sigma)
    W=np.exp(-.5*(D/sigma)**2);W[~wet,:]=0;W[:,~wet]=0
    np.fill_diagonal(W,1.)
    T=W/W.sum(1,keepdims=True)
    assert np.allclose(T.sum(1),1) and not T[np.ix_(wet,~wet)].any()
    return T
def propagate(init,st,root,Ts,strict):
    mass=init.copy();surv=init.copy();hit=0.
    for h,t in zip(st,Ts):
        if strict:mass[h!=1]=0;surv[h!=1]=0
        mass=mass@t;surv=surv@t
        if h[root]==1:hit+=surv[root];surv[root]=0
    end=mass[root] if st[-1,root]==1 else 0.
    assert -.0000001<=hit<=1.0000001 and 0<=end<=1.0000001
    return float(hit),float(end)
# Test blocked bridge and all-wet movement, no wet->unknown transitions.
ed=np.array([[0,1],[1,2]]);km=np.array([.2,.2]);wet=np.array([1,1,1]);dry=np.array([1,0,1]);assert kernel(dry,ed,km,1)[0,2]==0 and kernel(wet,ed,km,1)[0,2]>0
assert propagate(np.array([1.,0.,0.]),np.array([dry,dry]),2,[kernel(dry,ed,km,1)]*2,True)[0]==0
for pair,g in e[e.pairid.isin(v.pairid)].groupby('pairid'):
    x=p.loc[pair];paths=[tuple(map(int,a.split(';'))) for a in g.path]
    ids=np.array(sorted(set().union(*map(set,paths))),np.int64);nodes[pair]=set(ids);ix={r:i for i,r in enumerate(ids)};root=ix[int(x.root_reach)]
    ed=np.array(sorted({tuple(sorted((ix[a],ix[b]))) for path in paths for a,b in zip(path,path[1:])}),int).reshape(-1,2)
    length=ll.loc[ids].to_numpy();km=np.maximum(.001,(length[ed[:,0]]+length[ed[:,1]])/2)
    A=csr_matrix((np.r_[km,km],(np.r_[ed[:,0],ed[:,1]],np.r_[ed[:,1],ed[:,0]])),shape=(len(ids),len(ids)))
    dist=dijkstra(A,directed=False,indices=root);mo=x.months.split(';')
    st=s.reindex(pd.MultiIndex.from_product([ids,mo],names=['reach_id','month'])).fillna(-1).to_numpy(np.int8).reshape(len(ids),len(mo)).T
    z={'pairid':pair,'root_persist':float((st[:,root]==1).mean()),'root_gap':float((st[:,root]!=1).any())}
    Ts={a:[kernel(h,ed,km,a) for h in st] for a in scales}
    for radius in radii:
        mask=(dist<=radius)&(dist>0)
        n=int(mask.sum());init=mask&(st[0]==1);weights=np.maximum(length,0.001)*init
        z.update({f'local_nodes_{radius}':n,f'local_length_{radius}':float(length[mask].sum()),f'local_wet_{radius}':float((st[:,mask]==1).mean()) if n else 0.,f'local_known_{radius}':float((st[:,mask]>=0).mean()) if n else 0.,f'local_persistent_{radius}':float((st[:,mask]==1).all(0).mean()) if n else 0.,f'local_init_{radius}':int(init.sum())})
        weights=weights/max(weights.sum(),1e-12)
        for sigma in scales:
            for strict in [True,False]:
                hit,end=propagate(weights,st,root,Ts[sigma],strict)
                z[f'arrive_{radius}_{sigma}_{int(strict)}']=hit;z[f'end_{radius}_{sigma}_{int(strict)}']=end
    rows.append(z)
f=pd.DataFrame(rows);assert f.pairid.is_unique
f.to_csv(o/'pair_features.csv',index=False)
v=v.merge(f,on='pairid',validate='many_to_one');assert len(v)>0
for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes']
remote=w+[k for k in v if k.startswith('generic_')]+['present','donor_count','nearest_geo','nearest_net','donor_wet','donor_known','g_4_lower_0_end','g_4_upper_0_end','g_4_lower_1_end','g_12_lower_0_end','g_12_upper_0_end','g_12_lower_1_end','neutral_4_ever','neutral_4_root','neutral_12_ever','neutral_12_root']
local=[k for k in f if k.startswith('local_')]+['root_persist','root_gap']
# Predeclared 1/5/10 km sensitivity; strict wet-only paths primary; no outcome selection.
movement=[k for k in f if k.startswith(('arrive_','end_')) and k.endswith('_1')]
# Species history interaction is prior-only, since local hypothetical sources are not taxon-specific.
inter=[]
for k in movement:
    name='history_x_'+k;v[name]=v[k]*v.history_freq;inter.append(name)
models={'water':w,'remote':remote,'local_water':w+local,'local_move':w+local+movement,'joint_water':remote+local,'joint_move':remote+local+movement,'history_move':remote+local+movement+inter,'boids':remote+['actual_4_ever','actual_4_root','actual_4_niche','actual_12_ever','actual_12_root','actual_12_niche']}
comp=[('local_water','water'),('local_move','local_water'),('local_move','water'),('joint_water','remote'),('joint_move','joint_water'),('joint_move','remote'),('history_move','joint_move'),('joint_move','boids'),('joint_move','water')]
res=[];support=[];skips=[]
def ci(x):return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist() if len(x)>=10 else [None,None]
for mode,z in v.groupby('mode'):
    z=z.sort_values(['pairid','species_name']).reset_index(drop=True);y=z.y.to_numpy()
    for reg,sub in [('ALL',z),*z.groupby('region')]:
        t=sub.drop_duplicates('pairid')
        support.append(dict(mode=mode,region=reg,rows=len(sub),pairs=len(t),blocks=t.river_block.nunique(),**{f'init_{r}':int(t[f'local_init_{r}'].gt(0).sum()) for r in radii},**{f'arrive_{r}':int(t[f'arrive_{r}_1.0_1'].gt(0).sum()) for r in radii}))
    def fit(tr,te):
        if not len(te):return None
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test};tr=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:return None
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cols],y[tr]).predict_proba(z.iloc[te][cols])[:,1] for m,cols in models.items()}
    def score(te,r,split,reg):
        if r is None:skips.append(dict(mode=mode,split=split,region=reg,n=len(te)));return
        E=pd.DataFrame({m:(y[te]-p)**2 for m,p in r.items()});B=E.groupby(z.iloc[te].river_block.reset_index(drop=True)).mean()
        for m,b in comp:
            d=(B[b]-B[m]).to_numpy();res.append(dict(mode=mode,split=split,region=reg,n=len(te),blocks=len(d),candidate=m,reference=b,gain=float(d.mean()),ci95=ci(d)))
    if z.river_block.nunique()>=5:
        pp={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z.river_block):
            r=fit(tr,te)
            if r is not None:
                for m,q in r.items():pp[m][te]=q
        te=np.flatnonzero(np.isfinite(pp['water']))
        if len(te):
            score(te,{m:q[te] for m,q in pp.items()},'river_block','ALL')
    for reg in z.region.unique():
        t=z.region.eq(reg);tr=np.flatnonzero(~t&~z.river_block.isin(z.loc[t,'river_block'])&~z.source.isin(z.loc[t,'source']));te=np.flatnonzero(t);score(te,fit(tr,te),'realm',reg)
    t=z.fresh_block.astype(bool);tr=np.flatnonzero(~t);te=np.flatnonzero(t)
    for split,k in [('fresh_block',tr),('fresh_block_project',tr[~z.iloc[tr].source.isin(z.iloc[te].source).to_numpy()])]:score(te,fit(k,te),split,'ALL')
s=dict(support=support,results=res,skips=skips,note='Exploratory potential refuge scenario, no observed occupancy in local nodes. Corridor union omits side branches. fixed 0.1/1 km monthly kernels are sensitivity, not fishmove calibration. Strict wet-only and dormant sensitivity; prediction only strict. Local water controls for node count, length, wet/known/persistence/init. Target excluded as source. No reproduction model or generation claim. Fresh relative to prior panel.')
(o/'summary.json').write_text(json.dumps(s,indent=2));pd.DataFrame(res).to_csv(o/'predictions.csv',index=False)
print('LOCAL_REFUGE '+json.dumps(dict(support=support,results=[x for x in res if x['region']=='ALL' or x['candidate']=='joint_move'],skips=skips)),flush=True)
