"""Reappearance predictions on expanded supply corridors, before target outcomes."""
from pathlib import Path
from collections import defaultdict
import argparse,json,zipfile
import numpy as np,pandas as pd
from rivfishtime_frame import readcsv,prepare
from fish_donor_long_kernel import Net,test
def main(shard):
    test()
    p=pd.read_csv('corridor_frame/pairs.csv',dtype={'series':str,'river_block':str})
    e=pd.read_csv('corridor_frame/donors.csv',dtype={'donor_series':str})
    e=e[e.pairid.isin(p.sort_values('pairid').iloc[shard::24].pairid)]
    p=p.set_index('pairid')
    s=pd.read_csv('corridor_states/reach_states.csv').set_index(['reach_id','month']).state;assert s.index.is_unique
    lengths=pd.read_csv('corridor_frame/reach_lengths.csv').set_index('reach_id').length_km
    src=Path('historical_frame/source')
    with zipfile.ZipFile(src/'RivFishTIME_SurveyTable.csv.zip') as z:
        n=[k for k in z.namelist() if Path(k).name.lower()=='rivfishtime_surveytable.csv'];assert len(n)==1
        a,_=readcsv(z.read(n[0]))
    b,_=readcsv((src/'RivFishTIME_TimeseriesTable.csv').read_bytes());md,ev,_=prepare(a,b)
    hist=defaultdict(list)
    for (ts,y,q),v in ev.items():hist[(ts,q)].append((y,v['unit'],v['species']))
    rows=[];audit=[]
    for pair,g in e.groupby('pairid'):
        x=p.loc[pair];ts=x.series;year=int(x.year);q=int(x.quarter)
        a=ev[(ts,year-1,q)];b=ev[(ts,year,q)]
        h=[(y,sp) for y,u,sp in hist[(ts,q)] if y<=year-1 and u==a['unit']]
        risk=set().union(*(sp for y,sp in h if y<year-1))-a['species'];assert len(risk)==x.risk
        period=pd.Period(f'{year}Q{q}',freq='Q')-(4 if x['mode']=='annual' else 2)
        donor={str(r.donor_series):ev[(str(r.donor_series),period.year,period.quarter)]['species'] for r in g.itertuples(index=False)}
        for r in g.itertuples(index=False):assert ev[(str(r.donor_series),period.year,period.quarter)]['unit']==a['unit']
        paths=[tuple(map(int,z.split(';'))) for z in g.path];ids=np.array(sorted(set().union(*map(set,paths))),np.int64);assert len(ids)==x.nodes
        node={r:i for i,r in enumerate(ids)};root=node[int(x.root_reach)]
        es=sorted({tuple(sorted((node[i],node[j]))) for path in paths for i,j in zip(path,path[1:])})
        edges=np.array(es,dtype=int).reshape(-1,2);ll=lengths.loc[ids].to_numpy()
        le=np.maximum(.001,(ll[edges[:,0]]+ll[edges[:,1]])/2)
        net=Net(ids,edges,le,root)
        for z,path in zip(g.itertuples(index=False),paths):assert abs(net.dist[node[path[0]]]-z.network_km)<1e-6
        mo=x.months.split(';');st=s.reindex(pd.MultiIndex.from_product([ids,mo],names=['reach_id','month'])).fillna(-1).to_numpy(np.int8).reshape(len(ids),len(mo)).T
        known=st>=0;wet=st==1;qm=float(known.mean());qmin=float(known.mean(1).min());eligible=qm>=.65 and qmin>=.4
        audit.append(dict(pairid=pair,mode=x['mode'],region=x.region,source=x.source,river_block=x.river_block,prior_pair=x.prior_pair,prior_series=x.prior_series,fresh_block=x.fresh_block,risk=len(risk),known=qm,knownmin=qmin,eligible=eligible,positive_risk=x.positive_risk,nodes=';'.join(map(str,ids))))
        if not eligible:continue
        wm=wet.sum(1)/np.maximum(known.sum(1),1);joint=known[1:]&known[:-1]
        base=dict(pairid=pair,series=ts,year=year,quarter=q,mode=x['mode'],region=x.region,source=x.source,river_block=x.river_block,prior_pair=x.prior_pair,prior_series=x.prior_series,fresh_block=x.fresh_block,log_n0=np.log1p(len(a['species'])),wetmean=float(wm.mean()),wetrange=float(np.ptp(wm)),wettrend=float(wm[-1]-wm[0]),known=qm,knownmin=qmin,switch=float(((st[1:]!=st[:-1])&joint).sum()/max(1,joint.sum())),root_wet=float(wet[:,root].mean()),root_known=float(known[:,root].mean()),nodes=len(ids),surveyed_nodes=g.donor_reach.nunique())
        allwet=tuple(np.flatnonzero(wet[0]))
        for budget in [4,12]:
            for upper in [False,True]:
                aa,bb=net.access(st,allwet,budget,upper,False);base[f'generic_{budget}_{int(upper)}_ever']=aa;base[f'generic_{budget}_{int(upper)}_end']=bb
        cache={}
        for sp in sorted(risk):
            g1=g[g.donor_series.map(lambda u:sp in donor[u])]
            orig=tuple(sorted({node[int(r)] for r in g1.donor_reach}));pos=[y for y,sp0 in h if sp in sp0]
            if orig not in cache:cache[orig]=net.features(st,orig)
            rows.append(dict(**base,species_name=sp,y=int(sp in b['species']),history_n=len(h),history_freq=len(pos)/len(h),years_since=year-1-max(pos),present=int(bool(orig)),donor_count=len(orig),nearest_geo=float(g1.geo_km.min()) if orig else 0.,nearest_net=float(g1.network_km.min()) if orig else 0.,donor_wet=float(wet[:,list(orig)].mean()) if orig else 0.,donor_known=float(known[:,list(orig)].mean()) if orig else 0.,**cache[orig]))
    o=Path('corridor_sim');o.mkdir(exist_ok=True)
    pd.DataFrame(audit).to_csv(o/f'audit_{shard}.csv',index=False)
    pd.DataFrame(rows).to_csv(o/f'risk_{shard}.csv',index=False)
    print('CORRIDOR_SIM',shard,len(audit),len(rows),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--shard',type=int,required=True);main(p.parse_args().shard)
