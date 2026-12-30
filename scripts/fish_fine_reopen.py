"""Observed root re-detection and nearby persistent wet support.
No fish occupancy or actual continuous wet paths inferred. Paired spatial null
preserves complete per-node observation masks, initial states and monthly water count.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
o=Path('reopen');o.mkdir(exist_ok=True)
a=pd.read_csv('fine_results/fine_point_month.csv')
v=pd.read_csv('coarse_results/risk_panel.csv',dtype={'series':str,'river_block':str})
v=v[v['mode'].eq('recent')]
nodes={k:set().union(*(set(map(int,x.split(';'))) for x in z.path)) for k,z in pd.read_csv('coarse_frame/donors.csv').groupby('pairid')}
f=pd.read_csv('fine_boids/features.csv')
c=pd.read_csv('glad_states/reach_states.csv')[['reach_id','month','state']].rename(columns={'reach_id':'original_reach','state':'glad_coarse'})
a=a.merge(c,on=['original_reach','month'],validate='many_to_one')
assert not a.duplicated(['pairid','month','offset_m']).any()
# Compare the same GLAD product at two sampling supports, not fused vs GLAD.
same=[]
for (pair,mo),g in a.groupby(['pairid','month']):
    st=g.state.to_numpy();root=g.loc[g.offset_m.eq(0),'state'].item();co=g.glad_coarse.iloc[0];assert g.glad_coarse.nunique()==1
    same.append(dict(pairid=pair,month=mo,region=g.region.iloc[0],nknown=int((st>=0).sum()),mixed=bool((st==1).any()&(st==0).any()),coarse=int(co),fine_root=int(root),coarse_nonwater_local_wet=bool(co==0 and (st==1).any()),coarse_wet_local_nonwater=bool(co==1 and (st==0).any())))
same=pd.DataFrame(same);same.to_csv(o/'same_product.csv',index=False)
def event(st,root):
    wet=st==1;n=st.shape[1];r=(st[:-1,root]==0)&wet[1:,root];count=0;num=0;frac=0.;adj=0;maxsupport=0
    for t in np.flatnonzero(r):
        old=wet[t]&wet[t+1];old[root]=False
        count+=int(old.any());num+=int(old.sum())
        connected=np.zeros(n,bool);connected[root]=True
        for i in range(root-1,-1,-1):
            if not wet[t+1,i]:break
            connected[i]=True
        for i in range(root+1,n):
            if not wet[t+1,i]:break
            connected[i]=True
        k=int((old&connected).sum());adj+=int(k>0);frac+=k/max(1,int(old.sum()));maxsupport=max(maxsupport,k)
    return np.array([int(r.sum()),count,num/max(1,n-1),adj,frac,maxsupport/max(1,n-1)],float)
assert event(np.array([[1,0,0],[1,0,1],[1,1,1]]),1)[3]==1
assert event(np.array([[1,0,0],[1,0,0],[1,-1,1]]),1)[0]==0
rows=[]
for pair,g in a[a.pairid.isin(f.pairid)].groupby('pairid'):
    h=g.pivot(index='month',columns='offset_m',values='state').sort_index().sort_index(axis=1)
    off=h.columns.to_numpy();st=h.to_numpy(np.int8);root=int(np.flatnonzero(off==0)[0]);n=len(off);assert len(st)==3 and np.all(np.diff(off)==100)
    known=st>=0;assert known.mean()>=.65 and known.mean(1).min()>=.4
    act=event(st,root);groups={}
    for i in range(n):
        if i!=root:groups.setdefault((int(st[0,i]),*map(bool,known[:,i])),[]).append(i)
    rng=np.random.default_rng(791);null=[]
    for _ in range(64):
        perm=np.arange(n)
        for ix in groups.values():perm[ix]=rng.permutation(ix)
        sh=st[:,perm];assert np.array_equal(sh[0],st[0]) and np.array_equal(sh[:,root],st[:,root]) and np.array_equal(sh<0,st<0) and np.array_equal(np.sort(sh,axis=1),np.sort(st,axis=1))
        null.append(event(sh,root))
    nn=np.mean(null,axis=0);assert np.allclose(act[:3],nn[:3])
    rows.append(dict(pairid=pair,root_all_known=bool(known[:,root].all()),rewet_count=act[0],refuge_event=act[1],refuge_amount=act[2],reconnect_event=act[3],connected_share=act[4],max_support=act[5],null_reconnect_event=nn[3],null_share=nn[4],null_max=nn[5],excess_event=act[3]-nn[3],excess_share=act[4]-nn[4]))
e=pd.DataFrame(rows);assert e.pairid.is_unique;e.to_csv(o/'events.csv',index=False)
v=v.merge(f,on='pairid',validate='many_to_one').merge(e,on='pairid',validate='many_to_one')
for q in [2,3,4]:v[f'season_{q}']=(v.quarter==q).astype(int)
w=['year','season_2','season_3','season_4','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes']
remote=w+[k for k in v if k.startswith('generic_')]+['present','donor_count','nearest_geo','nearest_net','donor_wet','donor_known','g_4_lower_0_end','g_4_upper_0_end','g_4_lower_1_end','g_12_lower_0_end','g_12_upper_0_end','g_12_lower_1_end','neutral_4_ever','neutral_4_root','neutral_12_ever','neutral_12_root']
fine=[k for k in f if k.startswith('fine_')]
models={'water':w,'remote':remote,'fine':remote+fine,'rewet':remote+fine+['rewet_count'],'refuge':remote+fine+['rewet_count','refuge_event','refuge_amount']}
models['actual']=models['refuge']+['reconnect_event','connected_share','max_support']
models['null']=models['refuge']+['null_reconnect_event','null_share','null_max']
models['excess']=models['null']+['excess_event','excess_share']
comp=[('rewet','fine'),('refuge','rewet'),('actual','refuge'),('actual','null'),('excess','null'),('actual','remote'),('actual','water')]
res=[];support=[];skips=[];associations=[]
def ci(x):return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist() if len(x)>=10 else [None,None]
def residual(X,g,h):
    gi,gu=pd.factorize(g);hi,hu=pd.factorize(h);n=len(X)
    D=csr_matrix((np.ones(2*n),(np.r_[np.arange(n),np.arange(n)],np.r_[gi,hi+len(gu)])),shape=(n,len(gu)+len(hu)))
    return pd.DataFrame({k:X[k].to_numpy(float)-D@lsmr(D,X[k].to_numpy(float),atol=1e-11,btol=1e-11,maxiter=10000)[0] for k in X},index=X.index)
for scope,z in [('all',v),('snap_le250',v[v.fine_snap.le(250)]),('root_known',v[v.root_all_known]),('rewet_only',v[v.rewet_count.gt(0)])]:
    z=z.sort_values(['pairid','species_name']).reset_index(drop=True);y=z.y.to_numpy()
    for reg,g in [('ALL',z),*z.groupby('region')]:
        t=g.drop_duplicates('pairid')
        support.append(dict(scope=scope,region=reg,n=len(g),pairs=len(t),blocks=t.river_block.nunique(),rewet=int(t.rewet_count.gt(0).sum()),refuge=int(t.refuge_event.gt(0).sum()),reconnect=int(t.reconnect_event.gt(0).sum()),nonzero_excess=int(t.excess_share.abs().gt(1e-10).sum())))
    def fit(tr,te):
        if not len(te):return None
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test};tr=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:return None
        return {m:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
    def score(te,r,split,reg):
        if r is None:skips.append(dict(scope=scope,split=split,region=reg,n=len(te)));return
        er=pd.DataFrame({m:(y[te]-pr)**2 for m,pr in r.items()});B=er.groupby(z.iloc[te].river_block.reset_index(drop=True)).mean()
        pp=pd.DataFrame(r);pp['y']=y[te];pp['pair']=z.iloc[te].pairid.to_numpy();pp['block']=z.iloc[te].river_block.to_numpy()
        q=pp.groupby(['block','pair']).mean();C=pd.DataFrame({m:(q.y-q[m])**2 for m in r}).groupby(level=0).mean()
        for m,b in comp:
            d=(B[b]-B[m]).to_numpy();dc=(C[b]-C[m]).to_numpy();res.append(dict(scope=scope,split=split,region=reg,n=len(te),blocks=len(d),candidate=m,reference=b,gain=float(d.mean()),ci95=ci(d),community_gain=float(dc.mean()),community_ci95=ci(dc)))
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
    for target,ctrl in [('rewet_count',['fine_wet','fine_root_wet','fine_known','history_freq','years_since','year']),('refuge_event',['rewet_count','fine_wet','fine_root_wet','fine_known','history_freq','years_since','year']),('excess_share',['rewet_count','refuge_amount','null_share','fine_wet','fine_root_wet','fine_known','history_freq','years_since','year'])]:
        t=z[z.groupby('series')[target].transform('nunique').gt(1)].reset_index(drop=True)
        rec=dict(scope=scope,feature=target,n=len(t),series=t.series.nunique(),blocks=t.river_block.nunique(),species=t.species_name.nunique())
        if len(t)<100 or t.river_block.nunique()<10 or t.species_name.nunique()<10:associations.append(dict(**rec,status='INSUFFICIENT'));continue
        R=residual(t[['y',target,*ctrl]],t.series,t.species_name);X=R.drop(columns='y');X=X.loc[:,X.std()>1e-9]
        if target not in X or np.linalg.matrix_rank(X)<X.shape[1]:associations.append(dict(**rec,status='COLLINEAR'));continue
        m=sm.OLS(R.y,X).fit(cov_type='cluster',cov_kwds={'groups':np.column_stack([pd.factorize(t.river_block)[0],pd.factorize(t.species_name)[0]])})
        associations.append(dict(**rec,status='FIT',beta=float(m.params[target]),ci95=[float(k) if np.isfinite(k) else None for k in m.conf_int().loc[target]]))
same_summary=[]
for reg,g in [('ALL',same),*same.groupby('region')]:
    t=g[g.nknown.ge(2)];same_summary.append(dict(region=reg,n=len(t),mixed=int(t.mixed.sum()),coarse_nonwater_local_wet=int(t.coarse_nonwater_local_wet.sum()),coarse_wet_local_nonwater=int(t.coarse_wet_local_nonwater.sum())))
out=dict(same_product=same_summary,support=support,results=res,associations=associations,skips=skips,note='Exploratory post macro. Re-detection is observed root 0 to 1, not field-verified rewetting. Potential refuges observed wet before and after transition; adjacent sampled wet points are proxy, not confirmed passability. Null preserves each monthly water amount, missing mask, initial source states and root chronology. No observed fish occupancy of refuge; fixed effects associative, not causal. Fresh relative to prior frame, not genuinely predeclared novel basin.')
(o/'summary.json').write_text(json.dumps(out,indent=2));pd.DataFrame(res).to_csv(o/'predictions.csv',index=False);pd.DataFrame(associations).to_csv(o/'associations.csv',index=False)
print('REOPEN_RESULT '+json.dumps(dict(same_product=same_summary,support=support,results=[r for r in res if r['region']=='ALL' or r['candidate']=='excess'],associations=associations,skips=skips)),flush=True)
