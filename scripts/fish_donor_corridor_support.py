"""Exploratory support audit after expanded macro: path-water burden, source observation, agent movement and niche.
Never interpret partial water support as a traversable corridor.
"""
from pathlib import Path
import json,zipfile
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from rivfishtime_frame import readcsv,prepare
o=Path('corridor_support');o.mkdir(exist_ok=True)
v=pd.read_csv('corridor_results/risk_panel.csv',dtype={'series':str,'river_block':str})
a=pd.read_csv('corridor_results/coverage.csv',dtype={'river_block':str})
p=pd.read_csv('corridor_frame/pairs.csv',dtype={'series':str,'river_block':str}).set_index('pairid')
e=pd.read_csv('corridor_frame/donors.csv',dtype={'donor_series':str})
s=pd.read_csv('corridor_states/reach_states.csv').set_index(['reach_id','month']).state
ll=pd.read_csv('corridor_frame/reach_lengths.csv').set_index('reach_id').length_km
assert not v.duplicated(['pairid','species_name']).any() and a.pairid.is_unique and s.index.is_unique
src=Path('historical_frame/source')
with zipfile.ZipFile(src/'RivFishTIME_SurveyTable.csv.zip') as z:
    n=[k for k in z.namelist() if Path(k).name.lower()=='rivfishtime_surveytable.csv'];assert len(n)==1
    x,_=readcsv(z.read(n[0]))
x0,_=readcsv((src/'RivFishTIME_TimeseriesTable.csv').read_bytes());md,ev,_=prepare(x,x0)
def feature(path,months):
    ids=np.array(list(map(int,path.split(';'))),dtype=np.int64)
    st=s.reindex(pd.MultiIndex.from_product([ids,months],names=['reach_id','month'])).fillna(-1).to_numpy(np.int8).reshape(len(ids),len(months)).T
    w=ll.loc[ids].to_numpy(float);w=np.maximum(w,.001);w/=w.sum()
    out={'path_known':float(np.mean((st>=0)@w))}
    for tag,ok in [('lo',st==1),('hi',st!=0)]:
        out['wet_'+tag]=float(np.mean(ok@w))
        out['prefix_'+tag]=float(np.mean(np.cumprod(ok,axis=1)@w))
        out['full_'+tag]=float(ok.all(1).mean())
    assert out['wet_lo']<=out['wet_hi']+1e-10 and out['prefix_lo']<=out['prefix_hi']+1e-10
    return out
pos=v[v.present.eq(1)].copy();rows=[]
for pair,g in e[e.pairid.isin(pos.pairid)].groupby('pairid'):
    x=p.loc[pair];period=pd.Period(f'{int(x.year)}Q{int(x.quarter)}',freq='Q')-(4 if x['mode']=='annual' else 2)
    z=pos[pos.pairid.eq(pair)]
    # Distinct donor reach, not repeated sampling series at the same reach.
    inventory={};f={}
    for r in g.itertuples(index=False):
        rr=int(r.donor_reach);inventory.setdefault(rr,set()).update(ev[(r.donor_series,period.year,period.quarter)]['species'])
        if rr not in f:f[rr]=feature(r.path,x.months.split(';'))
    for r in z.itertuples(index=False):
        donors=[k for k,sp in inventory.items() if r.species_name in sp]
        assert len(donors)==r.donor_count and donors
        rows.append(dict(pairid=pair,species_name=r.species_name,**{k:float(np.mean([f[d][k] for d in donors])) for k in next(iter(f.values()))}))
q=pos.merge(pd.DataFrame(rows),on=['pairid','species_name'],validate='one_to_one');assert len(q)==len(pos)
q.to_csv(o/'positive_donor_path_panel.csv',index=False)
nodes={r.pairid:set(map(int,r.nodes.split(';'))) for r in a.itertuples(index=False)}
parent={k:k for k in a.river_block.unique()}
def find(x):
    while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
    return x
seen={}
for r in a[a.eligible].itertuples(index=False):
    for k in nodes[r.pairid]:
        if k in seen:
            u,w=find(r.river_block),find(seen[k])
            if u!=w:parent[max(u,w)]=min(u,w)
        else:seen[k]=r.river_block
v['cluster']=v.river_block.map(find);q['cluster']=q.river_block.map(find)
features=['g_4_lower_0_end','g_4_lower_1_end','g_4_upper_0_end','neutral_4_ever','actual_4_ever','actual_4_niche','wet_lo','wet_hi','prefix_lo','prefix_hi','full_lo','full_hi','path_known']
support=[];coverage=[];assoc=[];pred=[]
for (mode,region),z in a.groupby(['mode','region']):
    for cutmean,cutmin in [(.65,.4),(.5,.2),(.4,.1)]:
        t=z[z.known.ge(cutmean)&z.knownmin.ge(cutmin)]
        coverage.append(dict(mode=mode,region=region,mean_gate=cutmean,month_gate=cutmin,pairs=len(z),eligible=len(t),risk=int(t.risk.sum()),blocks=t.river_block.nunique(),known_median=float(z.known.median()),min_median=float(z.knownmin.median())))
for mode,z in q.groupby('mode'):
    for region,t in [('ALL',z),('FRESH_BLOCK',z[z.fresh_block])]+list(z.groupby('region')):
        for k in features:
            w=t[t.groupby('pairid')[k].transform('nunique').gt(1)]
            support.append(dict(mode=mode,region=region,feature=k,n=len(t),zero_fraction=float(t[k].eq(0).mean()) if len(t) else None,varying=len(w),pairs=w.pairid.nunique(),clusters=w.cluster.nunique()))
def residual(X,g,h):
    gi,gu=pd.factorize(g);hi,hu=pd.factorize(h);n=len(X)
    D=csr_matrix((np.ones(2*n),(np.r_[np.arange(n),np.arange(n)],np.r_[gi,hi+len(gu)])),shape=(n,len(gu)+len(hu)))
    out=pd.DataFrame({k:X[k].to_numpy(float)-D@lsmr(D,X[k].to_numpy(float),atol=1e-12,btol=1e-12,maxiter=10000)[0] for k in X},index=X.index)
    assert max(out.groupby(g).mean().abs().max().max(),out.groupby(h).mean().abs().max().max())<1e-7
    return out
def fe(z,mode,scope,k,ctrl):
    t=z[z.groupby('pairid')[k].transform('nunique').gt(1)].reset_index(drop=True)
    row=dict(mode=mode,scope=scope,feature=k,n=len(t),pairs=t.pairid.nunique(),blocks=t.cluster.nunique(),species=t.species_name.nunique())
    if len(t)<100 or t.cluster.nunique()<10 or t.species_name.nunique()<10 or t.y.nunique()<2:assoc.append(dict(**row,status='INSUFFICIENT'));return
    R=residual(t[['y',k,*ctrl]],t.pairid,t.species_name);X=R.drop(columns='y');X=X.loc[:,X.std()>1e-10]
    if k not in X or np.linalg.matrix_rank(X)<X.shape[1]:assoc.append(dict(**row,status='COLLINEAR'));return
    f=sm.OLS(R.y,X).fit(cov_type='cluster',cov_kwds={'groups':np.column_stack([pd.factorize(t.cluster)[0],pd.factorize(t.species_name)[0]])})
    assoc.append(dict(**row,status='FIT',beta=float(f.params[k]),ci95=[float(i) if np.isfinite(i) else None for i in f.conf_int().loc[k]]))
# Match exact target series/year/quarter/species across the two exposure windows.
keys=['series','year','quarter','species_name']
common=v[v['mode'].eq('annual')][keys].merge(v[v['mode'].eq('recent')][keys],on=keys,validate='one_to_one')
m=v.merge(common,on=keys,validate='many_to_one')
for mode,z in v.groupby('mode'):
    for tag,t in [('ALL',z),('prior',z[z.prior_pair]),('new',z[~z.prior_pair]),('matched_windows',m[m['mode'].eq(mode)])]:
        fe(t,mode,tag,'present',['history_freq','years_since'])
for mode,z in q.groupby('mode'):
    z=z.sort_values(['pairid','species_name']).reset_index(drop=True)
    z['log_distance']=np.log1p(z.nearest_net);z['log_donors']=np.log1p(z.donor_count)
    ctrl=['history_freq','years_since','log_distance','log_donors','donor_wet','donor_known','path_known']
    for region,t in [('ALL',z),('FRESH_BLOCK',z[z.fresh_block])]+list(z.groupby('region')):
        for k in ['wet_lo','prefix_lo','full_lo','wet_hi','prefix_hi','full_hi']:
            fe(t,mode,region,k,ctrl)
        for k in ['neutral_4_ever','actual_4_ever','actual_4_niche']:
            ext=ctrl+['wet_lo','prefix_lo','full_lo']
            if k.startswith('actual'):ext+=['neutral_4_ever']
            if k=='actual_4_niche':ext+=['actual_4_ever']
            fe(t,mode,region,k,ext)
    # Exploratory prediction restricted to observed-positive sources on common support.
    base=['year','history_n','history_freq','years_since','log_n0','wetmean','wetrange','wettrend','known','knownmin','switch','root_wet','root_known','nodes','surveyed_nodes','log_distance','log_donors','donor_wet','donor_known','path_known']
    models={'static':base,'path':base+['wet_lo','prefix_lo','full_lo'],'path_upper':base+['wet_hi','prefix_hi','full_hi'],'dynamic':base+['g_4_lower_0_end','g_4_lower_1_end','g_4_upper_0_end'],'neutral':base+['wet_lo','prefix_lo','full_lo','neutral_4_ever','neutral_4_root']}
    models['arrival']=models['neutral']+['actual_4_ever','actual_4_root']
    models['niche']=models['arrival']+['actual_4_niche']
    comp=[('path','static'),('path','dynamic'),('path','path_upper'),('neutral','path'),('arrival','neutral'),('niche','arrival')]
    y=z.y.to_numpy()
    def fit(tr,te):
        test=set().union(*(nodes[k] for k in z.iloc[te].pairid.unique()))
        bad={k for k in z.iloc[tr].pairid.unique() if nodes[k]&test};tr=tr[~z.iloc[tr].pairid.isin(bad).to_numpy()]
        if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:return None
        return {k:make_pipeline(StandardScaler(),LogisticRegression(C=.1,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for k,cs in models.items()}
    def score(ix,pp,split,region):
        E=pd.DataFrame({k:(y[ix]-f)**2 for k,f in pp.items()});B=E.groupby(z.iloc[ix].cluster.reset_index(drop=True)).mean()
        for k,b in comp:
            d=(B[b]-B[k]).to_numpy();ci=np.quantile(np.random.default_rng(791).choice(d,size=(2000,len(d)),replace=True).mean(1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            pred.append(dict(mode=mode,split=split,region=region,n=len(ix),blocks=len(d),candidate=k,reference=b,gain=float(d.mean()),ci95=ci,brier=float(E[k].mean()),baseline_brier=float(E[b].mean())))
    if z.cluster.nunique()>=5:
        pp={k:np.full(len(z),np.nan) for k in models}
        for tr,te in GroupKFold(5).split(z,y,z.cluster):
            r=fit(tr,te)
            if r is not None:
                for k,f in r.items():pp[k][te]=f
        ix=np.flatnonzero(np.isfinite(pp['static']))
        if len(ix):score(ix,{k:f[ix] for k,f in pp.items()},'corridor_block','ALL')
    for region in z.region.unique():
        te=np.flatnonzero(z.region.eq(region));tr=np.flatnonzero(~z.region.eq(region)&~z.cluster.isin(z.iloc[te].cluster)&~z.source.isin(z.iloc[te].source));r=fit(tr,te)
        if r is not None:score(te,r,'realm',region)
    te=np.flatnonzero(z.fresh_block);tr=np.flatnonzero(~z.fresh_block&~z.cluster.isin(z.iloc[te].cluster)&~z.source.isin(z.iloc[te].source));r=fit(tr,te)
    if r is not None:score(te,r,'fresh_block_project','ALL')
out=dict(coverage=coverage,support=support,matched_window_rows=len(common),association=assoc,predictions=pred,note='Exploratory after expanded outcome. Lower/upper partial route water fraction and source-side contiguous prefix are not verified passability. Lo/hi are extrema, not imputation. Relaxed coverage gates enumerate potential support only, no biological fitting at those gates. Same pair/species matched separately across exposure windows. Positive-donor predictive comparisons are restricted to that population; no full-community claim.')
(o/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item()))
pd.DataFrame(support).to_csv(o/'support.csv',index=False);pd.DataFrame(assoc).to_csv(o/'association.csv',index=False);pd.DataFrame(pred).to_csv(o/'predictions.csv',index=False)
print('CORRIDOR_SUPPORT '+json.dumps(dict(coverage=coverage,matched_window_rows=len(common),support=[x for x in support if x['region']=='ALL'],association=[x for x in assoc if x['status']=='FIT' or x['scope']=='ALL'],predictions=pred),default=lambda x:x.item()),flush=True)
