"""Build outcome-independent donor inventories, then score historical-pool reappearance."""
from pathlib import Path
from collections import defaultdict,Counter
import json,zipfile,argparse,math
import numpy as np,pandas as pd
from rivfishtime_frame import readcsv,prepare,geo
from fish_donor_kernel import Net,test
def main(shard):
    test()
    d=pd.read_csv('graph_mechanism/paired.csv',dtype={'series':str})
    d['pair']=np.arange(len(d))
    manifest=json.loads(Path('station_network/networks/manifest.json').read_text())['stations']
    m={str(z['series']):z for z in manifest}
    assert len(m)==len(manifest)
    src=Path('historical_frame/source')
    with zipfile.ZipFile(src/'RivFishTIME_SurveyTable.csv.zip') as z:
        n=[k for k in z.namelist() if Path(k).name.lower()=='rivfishtime_surveytable.csv'];assert len(n)==1
        a,_=readcsv(z.read(n[0]))
    b,_=readcsv((src/'RivFishTIME_TimeseriesTable.csv').read_bytes());md,ev,_=prepare(a,b)
    groups=defaultdict(list);hist=defaultdict(list)
    for ts in m:
        if ts in md:
            z=md[ts];groups[(z['SourceID'],z['HydroBasin'],z['Protocol'])].append(ts)
    for (ts,y,q),v in ev.items():hist[(ts,q)].append((y,v['unit'],v['species']))
    s=pd.read_csv('network_states/reach_states.csv').set_index(['reach_id','month']).state
    assert s.index.is_unique
    stats=Counter();rows=[];pair_rows=[];cache={}
    for file,gg in d.sort_values(['file','year','quarter','series']).iloc[shard::8].groupby('file'):
        with np.load(Path('station_network/networks')/file,allow_pickle=False) as f:
            ids=f['ids'];edges=f['edges'];length=f['edge_km'];root=int(f['root'])
        net=Net(ids,edges,length,root);node={int(r):i for i,r in enumerate(ids)}
        for x in gg.itertuples(index=False):
            ts=x.series;meta=md[ts];year=int(x.year);q=int(x.quarter)
            a=ev[(ts,year-1,q)];b=ev[(ts,year,q)];assert a['unit']==b['unit'] and len(a['species'])==x.n0 and len(b['species'])==x.n1
            h=[(y,sp) for y,u,sp in hist[(ts,q)] if y<=year-1 and u==a['unit']]
            earlier=[sp for y,sp in h if y<year-1]
            risk=set().union(*earlier)-a['species'] if earlier else set()
            stats['pairs']+=1;stats['risk_all']+=len(risk)
            if not risk:continue
            st=s.reindex(pd.MultiIndex.from_product([ids,x.before1.split(';')],names=['reach_id','month'])).fillna(-1).to_numpy(np.int8).reshape(len(ids),3).T
            group=(meta['SourceID'],meta['HydroBasin'],meta['Protocol']);near=[]
            coord=np.array(geo((meta['Latitude'],meta['Longitude'])))
            for other in groups[group]:
                z=md[other]
                if other==ts or z['SiteID']==meta['SiteID']:continue
                dist=2*6371.0088*math.asin(min(1.,np.linalg.norm(coord-np.array(geo((z['Latitude'],z['Longitude']))))/2))
                if not .15<=dist<=25:continue
                j=node.get(int(m[other]['root_reach']))
                # Same reach excluded: cannot resolve an inter-reach movement path.
                near.append((other,j,dist))
            for mode in ['annual','recent']:
                # Recent donor quarter ends before first exposure month, not within or after exposure.
                if mode=='annual':sy,sq=year-1,q
                else:
                    p=pd.Period(f'{year}Q{q}',freq='Q')-2;sy,sq=p.year,p.quarter
                assert pd.Period(f'{sy}Q{sq}',freq='Q').end_time < pd.to_datetime(x.before1.split(';')[0],format='%Y_%m')
                observed=[(other,j,dist,ev[(other,sy,sq)]['species']) for other,j,dist in near if (other,sy,sq) in ev and ev[(other,sy,sq)]['unit']==a['unit']]
                mapped=[(other,j,dist,sp) for other,j,dist,sp in observed if j is not None and j!=root and np.isfinite(net.dist[j])]
                pair_rows.append(dict(pair=x.pair,mode=mode,region=x.region,river_block=x.river_block,source=x.source,risk=len(risk),observed=len(observed),mapped=len(mapped),mapped_nodes=len({j for _,j,_,_ in mapped}),same_reach=sum(j==root for _,j,_,_ in observed)))
                if not mapped:continue
                stats[mode+'_pairs']+=1
                for sp in sorted(risk):
                    donors=[(other,j,dist) for other,j,dist,ss in mapped if sp in ss]
                    orig=tuple(sorted({j for _,j,_ in donors}))
                    k=(file,x.before1,orig)
                    if k not in cache:cache[k]=net.features(st,orig)
                    f=cache[k]
                    positive=[y for y,ss in h if sp in ss]
                    r=dict(pair=x.pair,series=ts,year=year,quarter=q,mode=mode,species_name=sp,region=x.region,river_block=x.river_block,source=x.source,y=int(sp in b['species']),history_n=len(h),history_freq=len(positive)/len(h),years_since=year-1-max(positive),log_n0=np.log1p(x.n0),wet0=x.wetmean_0,wet_change=x.delta_wetmean,wetrange0=x.wetrange_0,wetrange_change=x.delta_wetrange,switch0=x.switch_0,switch_change=x.delta_switch,known0=x.known_0,known_change=x.delta_known,static0=x.static_lower_component_0,static_change=x.delta_static_lower_component,global_access0=x.actual_lower_4_reach_final_0,global_access_change=x.delta_actual_lower_4_reach_final,global_upper0=x.actual_upper_4_reach_final_0,global_upper_change=x.delta_actual_upper_4_reach_final,donor_count=len(orig),surveyed_nodes=len({j for _,j,_,_ in mapped}),donor_site_count=len(donors),nearest_geo=min([dist for _,_,dist in donors],default=0.),nearest_net=min([net.dist[j] for j in orig],default=0.),donor_initial_wet=np.mean(st[0,list(orig)]==1) if orig else 0.,donor_wet=np.mean(st[:,list(orig)]==1) if orig else 0.,donor_known=np.mean(st[:,list(orig)]>=0) if orig else 0.,root_wet=np.mean(st[:,root]==1),root_known=np.mean(st[:,root]>=0),**f)
                    rows.append(r)
        cache.clear()
    o=Path('donor_shards');o.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(o/f'risk_{shard}.csv',index=False)
    pd.DataFrame(pair_rows).to_csv(o/f'audit_{shard}.csv',index=False)
    (o/f'count_{shard}.json').write_text(json.dumps(dict(stats)))
    print('DONOR_SHARD',shard,len(rows),dict(stats),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--shard',type=int,required=True);main(p.parse_args().shard)
