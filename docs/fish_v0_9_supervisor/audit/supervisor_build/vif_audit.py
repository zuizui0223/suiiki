"""Outcome-blind diagnostic across fixed support, after water remeasurement."""
from pathlib import Path
import sys, os, json
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'patch/scripts'))
os.chdir(root/'paired_work')
import numpy as np, pandas as pd
from scipy.stats import t
from fish_water_paired_precision import holm
from fish_water_remeasurement_frame import panel, checked_csv
from fish_water_remeasurement_reduce import WATER,B,T,S,I,Y,CONTRASTS,FOCAL
from fish_water_paired_precision import METRIC_SHA,FOCAL_SHA
d,e=panel(); ref=d[d.basin.isin(e.basin)]
m=checked_csv('remeasure_results/basin_descriptor_support.csv',METRIC_SHA)
f=checked_csv('remeasure_results/focal_effects.csv',FOCAL_SHA)
ds={k:d.drop(columns=WATER).merge(q[['basin']+WATER],on='basin',validate='one_to_one') for k,q in m[m.status.eq('OK')].groupby(['condition','period'])}
periods=['2019-21','2022-24']; c260=set.intersection(*[set(ds['fresh240',p].basin) for p in periods]); c224=set.intersection(*[set(ds[c,p].basin) for p in periods for c in ['fresh24_01','fresh96_01','fresh240']]); assert len(c260)==260 and len(c224)==224
sets=[('all361','archived',d),('paired260','archived',d[d.basin.isin(c260)])]+[('paired260','240_'+p,ds['fresh240',p][ds['fresh240',p].basin.isin(c260)]) for p in periods]+[('common224',c+'_'+p,ds[c,p][ds[c,p].basin.isin(c224)]) for p in periods for c in ['fresh24_01','fresh96_01','fresh240']]
# Keep original geographic, climate, observation and both water-amount controls.
# Only the second reduction additionally drops related water variability and expectations
# other than the spell null for the tested spell. No selection using outcomes or VIF.
rows=[]; cor=[]; all_vifs=[]
for cohort,exposure,g in sets:
 g=g.sort_values('basin').reset_index(drop=True)
 yy=(g[Y]-ref[Y].mean())/ref[Y].std(ddof=0).replace(0,1)
 for a,(v,w) in CONTRASTS.items():yy[a]=yy[v]-yy[w]
 for model in ['M3_isolation','M3i_interaction']:
  cols=B+T+S; A=(ref[cols]-ref[cols].mean())/ref[cols].std(ddof=0).replace(0,1)
  X=(g[cols]-ref[cols].mean())/ref[cols].std(ddof=0).replace(0,1)
  for a,b in (I if model=='M3i_interaction' else []):
   z=A[a]*A[b];X[a+'*'+b]=(X[a]*X[b]-z.mean())/(z.std(ddof=0) or 1)
  X=X.loc[:,X.std()>1e-10]; X=pd.concat([pd.Series(1.,index=X.index,name='const'),X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
  XX=X.to_numpy(); assert np.linalg.matrix_rank(XX)==XX.shape[1]
  xx=XX-XX.mean(axis=0); vif=np.diag(np.linalg.inv(XX.T@XX))*(xx**2).sum(axis=0)
  for term,v in zip(X.columns,vif):
   if term!='const':all_vifs.append(dict(cohort=cohort,exposure=exposure,model=model,term=term,vif=v))
  if model=='M3_isolation':
   corr=g[WATER+['mean_amount']].corr()
   for a in corr.columns:
    for b in corr.columns:
     if a<b:cor.append(dict(cohort=cohort,exposure=exposure,a=a,b=b,r=corr.loc[a,b]))
  for (mod,outcome,term),direction in FOCAL.items():
   if mod!=model:continue
   focal=term.split('*')[0]; inter='*' in term
   for spec in ['full','one_time','core_one_time']+(['two_pillars'] if focal in ['dry6_excess','calendar_excess'] else []):
    if spec=='full':Z=X
    else:
     terms=[x for x in T if x!=focal]
     iterms=[a+'*'+b for a,b in I if a+'*'+b!=term]
     if spec=='two_pillars':terms=[x for x in T if x not in ['dry6_excess','calendar_excess']]
     drop=set(terms+iterms)
     if spec=='core_one_time':
      drop|={'within_pixel_variance','variable_draw_share','interannual_variance'}
      if focal!='wet3_excess':drop.add('wet3_null')
      if focal!='dry6_excess':drop.add('dry6_null')
     Z=X.drop(columns=list(drop&set(X.columns)))
    z=Z.to_numpy(); zz=z-z.mean(axis=0); assert np.linalg.matrix_rank(z)==z.shape[1]
    inv=np.linalg.inv(z.T@z); j=Z.columns.get_loc(term); ss=float((zz[:,j]**2).sum()); vv=float(inv[j,j]*ss); sd=float(np.sqrt(ss/len(g)))
    y=yy[outcome].to_numpy(); coef=np.linalg.lstsq(z,y,rcond=None)[0]; residual=y-z@coef
    n,k=z.shape; G=g.block.nunique(); adj=np.sqrt(G/(G-1)*(n-1)/(n-k))
    scores=np.array([(inv@z[g.block.eq(b)].T@residual[g.block.eq(b)])[j] for b in sorted(g.block.unique())])*adj
    beta=coef[j];se=np.linalg.norm(scores);lo,hi=beta-t.ppf(.975,G-1)*se,beta+t.ppf(.975,G-1)*se
    rmse=np.sqrt(residual@residual/(n-k)); classic=rmse*np.sqrt(inv[j,j])
    rows.append(dict(cohort=cohort,exposure=exposure,model=model,outcome=outcome,term=term,spec=spec,n=n,blocks=G,k=k,vif=vv,sd=sd,ss=ss,rmse=rmse,se_classic=classic,se_cluster=se,cluster_multiplier=se/classic,beta=beta,lo=lo,hi=hi,p=2*t.sf(abs(beta/se),G-1),expected_direction=direction,same_sign=beta*direction>0))

out=pd.DataFrame(rows)
out['holm6_or2']=out.groupby(['cohort','exposure','spec']).p.transform(holm)
# Verify exact full fit reconstruction for the actual comparison cells.
for r in out[out.spec.eq('full') & out.cohort.isin(['all361','paired260'])].itertuples():
 if r.cohort=='all361': c,p,g='archived','2022-24','all361'
 elif r.exposure=='archived':c,p,g='fresh240','archived','paired_periods'
 else:c,p,g='fresh240',r.exposure.split('_')[-1],'paired_periods'
 q=f[(f.condition==c)&(f.period==p)&(f.cohort==g)&(f.scale=='frozen')&(f.model==r.model)&(f.outcome==r.outcome)&(f.term==r.term)].iloc[0]
 assert max(abs(q.beta-r.beta),abs(q.lo-r.lo),abs(q.hi-r.hi))<1e-8
o=root/'supervisor_build/vif';o.mkdir(exist_ok=True)
out.to_csv(o/'reduced_effects.csv',index=False);pd.DataFrame(all_vifs).to_csv(o/'vif.csv',index=False);pd.DataFrame(cor).to_csv(o/'water_correlations.csv',index=False)
cols=['exposure','outcome','spec','vif','sd','rmse','cluster_multiplier','beta','lo','hi','p','holm6_or2']
print(out[out.cohort.eq('paired260')][cols].round(3).to_string(index=False))
print('MAX WATER VIF');print(pd.DataFrame(all_vifs).query("cohort=='paired260' and model=='M3_isolation' and term in @WATER").pivot(index='term',columns='exposure',values='vif').round(2))
