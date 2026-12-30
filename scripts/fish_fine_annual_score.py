"""Fine observed water points, potential local occupancy scenario, fixed-clock boids.
No interpolation of states; adjacency is between consecutive sampled positions,
not verified continuous water. Initial sources are hypothetical, not fish observations.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from fish_donor_long_kernel import Net,test,POLICIES
POLICIES.update(memory=(True,False),social=(False,True))
test()
o=Path('fine_boids');o.mkdir(exist_ok=True)
a=pd.read_csv('fine_results/fine_point_month.csv')
v=pd.read_csv('coarse_results/risk_panel.csv',dtype={'series':str,'river_block':str})
v=v[v['mode'].eq('annual')]
assert not a.duplicated(['pairid','month','offset_m']).any()
nodes={k:set().union(*(set(map(int,s.split(';'))) for s in z.path)) for k,z in pd.read_csv('coarse_frame/donors.csv').groupby('pairid')}
rows=[];support=[]
for pair,g in a.groupby('pairid'):
    h=g.pivot(index='month',columns='offset_m',values='state').sort_index().sort_index(axis=1)
    off=h.columns.to_numpy();st=h.to_numpy(np.int8);n=len(off);assert len(st)==9 and (off==0).sum()==1 and np.all(np.diff(off)==100)
    known=st>=0;wet=st==1;root=int(np.flatnonzero(off==0)[0])
    orig=tuple(i for i in np.flatnonzero(wet[0]) if i!=root)
    snap=float(g.snap_distance_m.iloc[0]);eligible=n>=3 and known.mean()>=.65 and known.mean(1).min()>=.4
    support.append(dict(pairid=pair,region=g.region.iloc[0],n=n,known=float(known.mean()),min_known=float(known.mean(1).min()),orig=len(orig),snap=snap,eligible=bool(eligible)))
    if not eligible:continue
    ed=np.column_stack([np.arange(n-1),np.arange(1,n)])
    net=Net(np.arange(n),ed,np.full(n-1,.1),root)
    wm=wet.sum(1)/np.maximum(known.sum(1),1)
    z=dict(pairid=pair,fine_nodes=n,fine_known=float(known.mean()),fine_known_min=float(known.mean(1).min()),fine_wet=float(wm.mean()),fine_wet_range=float(np.ptp(wm)),fine_root_wet=float(wet[:,root].mean()),fine_root_known=float(known[:,root].mean()),fine_initial=len(orig)/n,fine_nearest=float(min(abs(off[i]) for i in orig)/1000) if orig else 0.,fine_persistent=float(wet.all(0).mean()),fine_snap=snap)
    # Permute complete water histories within identical observation masks and first-month state.
    # Keeps monthly marginal water amount, unknown pattern, initial sources and root unchanged.
    groups={}
    for i in range(n):
        if i!=root:groups.setdefault((int(st[0,i]),*map(bool,known[:,i])),[]).append(i)
    for budget in [4,12]:
        z[f'access_{budget}']=net.access(st,orig,budget,False,True)[0]
        for k,w in zip(['ever','root','active'],net.neutral_exact(st,orig,budget)):z[f'local_neutral_{budget}_{k}']=w
        permuted=[]
        for seed in [20261229,20261230]:
            rng=np.random.default_rng(seed);perm=np.arange(n)
            for ix in groups.values():perm[ix]=rng.permutation(ix)
            sh=st[:,perm];assert np.array_equal(sh[0],st[0]) and np.array_equal(sh[:,root],st[:,root]) and np.array_equal(sh<0,st<0) and np.array_equal(np.sort(sh,axis=1),np.sort(st,axis=1))
            permuted.append(net.neutral_exact(sh,orig,budget))
        for k,w in zip(['ever','root','active'],np.mean(permuted,axis=0)):z[f'null_{budget}_{k}']=float(w)
        for policy in ['neutral','memory','social','both']:
            ar=np.mean([net.agents(st,orig,budget,policy,seed) for seed in [20261229,20261230]],axis=0)
            for k,w in zip(['ever','root','active','niche'],ar):z[f'{policy}_mc_{budget}_{k}']=float(w)
    rows.append(z)
f=pd.DataFrame(rows);u=pd.DataFrame(support);f.to_csv(o/'features.csv',index=False);u.to_csv(o/'coverage.csv',index=False)
assert f.pairid.is_unique
v=v.merge(f,on='pairid',validate='many_to_one')
for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes']
remote=w+[k for k in v if k.startswith('generic_')]+['present','donor_count','nearest_geo','nearest_net','donor_wet','donor_known','g_4_lower_0_end','g_4_upper_0_end','g_4_lower_1_end','g_12_lower_0_end','g_12_upper_0_end','g_12_lower_1_end','neutral_4_ever','neutral_4_root','neutral_12_ever','neutral_12_root']
# Local and remote exact neutral features use separate prefixes.
fine=[k for k in f if k.startswith('fine_')]
def cols(prefix,ends):return [k for k in f if k.startswith(prefix) and any(k.endswith('_'+s) for s in ends)]
dy=[k for k in f if k.startswith('access_')]
neutral=cols('local_neutral_', ['ever','root'])
null=cols('null_', ['ever','root'])
mc=cols('neutral_mc_', ['ever','root'])
mem=cols('memory_mc_', ['ever','root']);soc=cols('social_mc_', ['ever','root']);bo=cols('both_mc_', ['ever','root']);ni=cols('both_mc_', ['niche'])
models={'water':w,'remote':remote,'fine_water':remote+fine,'connection':remote+fine+dy,'null':remote+fine+dy+null,'neutral':remote+fine+dy+neutral,'mc':remote+fine+dy+neutral+mc}
models['memory']=models['mc']+mem;models['social']=models['mc']+soc;models['both']=models['mc']+bo;models['niche']=models['both']+ni
comp=[('fine_water','remote'),('connection','fine_water'),('neutral','connection'),('neutral','null'),('memory','mc'),('social','mc'),('both','mc'),('niche','both'),('niche','remote'),('niche','water')]
res=[];skips=[]
def ci(x):return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist() if len(x)>=10 else [None,None]
for scope,z in [('all',v),('snap_le_250m',v[v.fine_snap.le(250)])]:
    z=z.sort_values(['pairid','species_name']).reset_index(drop=True);y=z.y.to_numpy()
    def fit(tr,te):
        if not len(te):return None
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test};tr=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:return None
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
    def score(te,r,split,reg):
        if r is None:skips.append(dict(scope=scope,split=split,region=reg,n=len(te)));return
        E=pd.DataFrame({m:(y[te]-pr)**2 for m,pr in r.items()});B=E.groupby(z.iloc[te].river_block.reset_index(drop=True)).mean()
        for m,b in comp:
            d=(B[b]-B[m]).to_numpy();res.append(dict(scope=scope,split=split,region=reg,n=len(te),blocks=len(d),candidate=m,reference=b,gain=float(d.mean()),ci95=ci(d)))
    if z.river_block.nunique()>=5:
        pp={m:np.full(len(z),np.nan) for m in models}
        for tr,te in GroupKFold(5).split(z,y,z.river_block):
            r=fit(tr,te)
            if r is not None:
                for m,p in r.items():pp[m][te]=p
        te=np.flatnonzero(np.isfinite(pp['water']))
        if len(te):score(te,{m:p[te] for m,p in pp.items()},'river_block','ALL')
    for reg in z.region.unique():
        t=z.region.eq(reg);tr=np.flatnonzero(~t&~z.river_block.isin(z.loc[t,'river_block'])&~z.source.isin(z.loc[t,'source']));te=np.flatnonzero(t);score(te,fit(tr,te),'realm',reg)
    t=z.fresh_block.astype(bool);tr=np.flatnonzero(~t);te=np.flatnonzero(t)
    for split,k in [('fresh_block',tr),('fresh_block_project',tr[~z.iloc[tr].source.isin(z.iloc[te].source).to_numpy()])]:score(te,fit(k,te),split,'ALL')
cv=[]
for reg,g in [('ALL',u),*u.groupby('region')]:
    t=g[g.eligible];ff=f[f.pairid.isin(t.pairid)]
    cv.append(dict(region=reg,pairs=len(g),eligible=len(t),potential=int(t.orig.gt(0).sum()),snap_le250=int(t.snap.le(250).sum()),arrival_nonzero=int(ff.local_neutral_12_ever.gt(1e-12).sum()),boids_nonzero=int(ff.both_mc_12_ever.gt(0).sum())))
s=dict(coverage=cv,results=res,skips=skips,note='All annual eligible coarse pairs; finer coverage gate fixed before results. Root-reach-only 100m sampled point graph, not continuous wet edges; local potential sources hypothetical, no empirical calibration of 4/12 moves or individual niche. Fixed 0.4/1.2 km per month maximum hop travel on this graph, not observed speed. Memory/social factorial compared with matched Monte Carlo neutral and exact neutral; shared-reach purge. Permutation preserves wet totals and missing mask. Exploratory, not fresh prospective basins.')
(o/'summary.json').write_text(json.dumps(s,indent=2));pd.DataFrame(res).to_csv(o/'predictions.csv',index=False)
print('FINE_BOIDS '+json.dumps(dict(coverage=cv,results=[x for x in res if x['region']=='ALL' or (x['candidate'] in ['neutral','niche'] and x['reference'] in ['null','water'])],skips=skips)),flush=True)
