"""Empirical dispersal scale audit; never infer observed individual tracks from kernels."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.special import ndtr
o=Path('movement_calibration')
d=pd.read_csv(o/'fishmove_study_rows.csv')
v=pd.read_csv('corridor_results/risk_panel.csv')
def norm(x):return x.astype(str).str.strip().str.lower().str.replace(r'\s+',' ',regex=True)
d['species_key']=norm(d.SPECIES);v['species_key']=norm(v.species_name)
cols=['TIME','SIGMA_STAT','SIGMA_MOB','p']
for c in cols:d[c]=pd.to_numeric(d[c],errors='coerce')
good=d[cols].notna().all(axis=1)&d.TIME.gt(0)&d.SIGMA_STAT.gt(0)&d.SIGMA_MOB.gt(0)&d.p.between(0,1)
t=d[good].copy()
# Data source parameters are fitted dispersal scales, not maximum travel rates.
q=v[v.present.eq(1)].copy()
q['window_days']=q['mode'].map({'annual':270,'recent':90})
assert q.window_days.notna().all()
out=[];summary=[]
for r in q.itertuples(index=False):
    w=t[t.species_key.eq(r.species_key)]
    m=w[w.TIME.between(r.window_days/2,r.window_days*2)]
    rec=dict(pairid=r.pairid,species_name=r.species_name,mode=r.mode,region=r.region,river_block=r.river_block,fresh_block=r.fresh_block,nearest_net_km=r.nearest_net,records_any=len(w),records_duration_matched=len(m))
    if len(m):
        distance=r.nearest_net*1000
        # Two-sided displacement tail, NOT graph traversal or first arrival.
        tail=2*(m.p*ndtr(-distance/m.SIGMA_STAT)+(1-m.p)*ndtr(-distance/m.SIGMA_MOB))
        # Aggregate repeated study labels first. No surrogate for missing species.
        by=m.assign(tail=tail).groupby('REP',dropna=False)['tail'].median()
        rec.update(study_groups=len(by),tail_median=float(by.median()),tail_min=float(by.min()),tail_max=float(by.max()),mobile_sigma_km_median=float(m.SIGMA_MOB.median()/1000),stationary_sigma_km_median=float(m.SIGMA_STAT.median()/1000),stationary_share_median=float(m.p.median()),boids4_zero=bool(r.actual_4_ever==0),boids12_zero=bool(r.actual_12_ever==0))
    out.append(rec)
f=pd.DataFrame(out);f.to_csv(o/'donor_movement_support.csv',index=False)
for mode,z in f.groupby('mode'):
    for region,g in [('ALL',z),*z.groupby('region'),('FRESH',z[z.fresh_block])]:
        n=g[g.records_duration_matched.gt(0)]
        rec=dict(mode=mode,region=region,rows=len(g),species=g.species_name.nunique(),matched_any=int(g.records_any.gt(0).sum()),matched_duration=len(n),matched_species=n.species_name.nunique(),blocks=n.river_block.nunique())
        if len(n):
            rec.update(median_distance_km=float(n.nearest_net_km.median()),median_mobile_sigma_km=float(n.mobile_sigma_km_median.median()),median_tail=float(n.tail_median.median()),tail_gt_001=int(n.tail_median.gt(.01).sum()),boids4_zero=int(n.boids4_zero.sum()),boids12_zero=int(n.boids12_zero.sum()))
        summary.append(rec)
s=dict(study_rows=len(d),valid_study_rows=len(t),study_species=t.species_key.nunique(),time_range_days=[float(t.TIME.min()),float(t.TIME.max())],direct_matches=summary,note='Direct species-name and study-duration factor-two gate. Sigma from fitted dispersal mixtures, not velocity, travel budget or maximum distance. Tail of absolute displacement is not probability of first arrival. No outcomes used and no extrapolation to unmatched species.')
(o/'summary.json').write_text(json.dumps(s,indent=2));print('FISHMOVE_SUPPORT '+json.dumps(s),flush=True)
