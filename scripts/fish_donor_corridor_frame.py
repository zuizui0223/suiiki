"""Expand observed-donor corridors on verified, basin-clipped RiverATLAS topology.

Selection uses metadata, previous surveys and static path distance, never future species response.
"""
from pathlib import Path
from collections import defaultdict,Counter
import json,zipfile,math,heapq
import numpy as np,pandas as pd,geopandas as gpd,shapely
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from rivfishtime_frame import readcsv,prepare,geo
o=Path('corridor_frame');o.mkdir(exist_ok=True);(o/'networks').mkdir(exist_ok=True)
p=pd.read_csv('historical_frame/survey_pairs.csv',dtype={'series':str})
old=pd.read_csv('graph_mechanism/paired.csv',dtype={'series':str})
old_keys=set(zip(old.series,old.year,old.quarter));old_series=set(old.series);old_blocks=set(old.river_block.astype(str))
snap=pd.read_csv('station_network/station_snap.csv',dtype={'series':str});assert snap.series.is_unique
ss=snap.set_index('series');matched=ss[ss.status.eq('MATCHED')]
src=Path('historical_frame/source')
with zipfile.ZipFile(src/'RivFishTIME_SurveyTable.csv.zip') as z:
    n=[k for k in z.namelist() if Path(k).name.lower()=='rivfishtime_surveytable.csv'];assert len(n)==1
    a,_=readcsv(z.read(n[0]))
b,_=readcsv((src/'RivFishTIME_TimeseriesTable.csv').read_bytes());md,ev,_=prepare(a,b)
files=sorted(Path('river_shards').glob('**/reach/*.parquet'));assert files
receipt=[json.loads(f.read_text()) for f in Path('river_shards').glob('**/source.json')]
assert len(receipt)==1 and receipt[0]['source_reaches']==8477883 and receipt[0]['all_positive_downstream_ids_resolved']
# All retained basin partitions, not just the target's original partition.
raw=pd.concat([pd.read_parquet(f,columns=['HYRIV_ID','NEXT_DOWN','LENGTH_KM']) for f in files],ignore_index=True)
assert raw.groupby('HYRIV_ID')[['NEXT_DOWN','LENGTH_KM']].nunique().max().max()==1
raw=raw.drop_duplicates('HYRIV_ID').sort_values('HYRIV_ID').reset_index(drop=True)
ids=raw.HYRIV_ID.to_numpy(np.int64);n=len(ids)
down=raw.NEXT_DOWN.to_numpy(np.int64);j=np.searchsorted(ids,down);valid=(j<n)&(ids[np.minimum(j,n-1)]==down)&(down!=ids)
i=np.flatnonzero(valid);j=j[valid];length=raw.LENGTH_KM.to_numpy(float);w=np.maximum(.001,(length[i]+length[j])/2)
# River graph has one downstream edge per reach; reciprocal duplicates are not summed.
assert not np.any(down[j]==ids[i])
A=csr_matrix((np.r_[w,w],(np.r_[i,j],np.r_[j,i])),shape=(n,n));A.sort_indices();graph_edge_count=len(i)
print('CORRIDOR_TOPOLOGY',n,len(i),flush=True)
def lookup(r):
    k=int(np.searchsorted(ids,int(r)));assert k<n and ids[k]==int(r);return k
def paths(root,targets,limit=100.):
    dist={root:0.};pred={};heap=[(0.,root)];pending=set(targets);out={}
    while heap and pending:
        d,u=heapq.heappop(heap)
        if d!=dist[u]:continue
        if d>limit:break
        if u in pending:
            pending.remove(u);chain=[u]
            while chain[-1]!=root:chain.append(pred[chain[-1]])
            out[u]=(d,chain)
        for k in range(A.indptr[u],A.indptr[u+1]):
            v=int(A.indices[k]);dd=d+float(A.data[k])
            if dd<=limit and dd<dist.get(v,float('inf')):
                dist[v]=dd;pred[v]=u;heapq.heappush(heap,(dd,v))
    return out
groups=defaultdict(list)
# All metadata sites, including those not yet snapped, to audit attrition.
for ts,z in md.items():groups[(z['SourceID'],z['HydroBasin'],z['Protocol'])].append(ts)
near={}
for key,tsids in groups.items():
    if len(tsids)<2:continue
    coords=np.array([geo((md[t]['Latitude'],md[t]['Longitude'])) for t in tsids])
    for i,j in cKDTree(coords).query_pairs(2*math.sin(25/(2*6371.0088)),output_type='ndarray'):
        u,v=tsids[i],tsids[j]
        if md[u]['SiteID']==md[v]['SiteID']:continue
        d=2*6371.0088*math.asin(min(1.,np.linalg.norm(coords[i]-coords[j])/2))
        if d<.15:continue
        if u in ss.index:near.setdefault(u,[]).append((v,d))
        if v in ss.index:near.setdefault(v,[]).append((u,d))
hist=defaultdict(list)
for (ts,y,q),v in ev.items():hist[(ts,q)].append((y,v['unit'],v['species']))
audit=[];edges=[];req=set();need=set();pairframe=[];used={}
# Fresh-target flag refers to prior 1430-pair frame, not all prior research.
for ts,z in p.groupby('series',sort=True):
    meta=md[ts];root_match=ts in matched.index
    root=lookup(matched.loc[ts,'reach_id']) if root_match else None
    cand=near.get(ts,[])
    mapped={u:lookup(matched.loc[u,'reach_id']) for u,_ in cand if u in matched.index}
    path=paths(root,{x for x in mapped.values() if x!=root}) if root_match and mapped else {}
    union=set()
    for x in z.itertuples(index=False):
        a=ev[(ts,x.year-1,x.quarter)]
        earlier=[sp for y,unit,sp in hist[(ts,x.quarter)] if y<x.year-1 and unit==a['unit']]
        risk=set().union(*earlier)-a['species'] if earlier else set()
        if not risk:continue
        key=(ts,x.year,x.quarter);prior=key in old_keys
        block=str(int(matched.loc[ts,'basin_index'])) if root_match else ''
        fresh_block=root_match and block not in old_blocks
        for mode in ['annual','recent']:
            outcome=pd.Period(f'{x.year}Q{x.quarter}',freq='Q')
            donor=outcome-(4 if mode=='annual' else 2)
            # Full calendar months strictly after donor quarter and before outcome quarter.
            months=pd.period_range(donor.end_time.to_period('M')+1,outcome.start_time.to_period('M')-1,freq='M').strftime('%Y_%m').tolist()
            assert len(months)==(9 if mode=='annual' else 3)
            obs=[(u,d,ev[(u,donor.year,donor.quarter)]['species']) for u,d in cand if (u,donor.year,donor.quarter) in ev and ev[(u,donor.year,donor.quarter)]['unit']==a['unit']]
            snapobs=[(u,d,sp) for u,d,sp in obs if u in mapped]
            same=[u for u,_,_ in snapobs if mapped[u]==root]
            connected=[(u,d,sp) for u,d,sp in snapobs if mapped[u] in path]
            pairid=f'{ts}|{x.year}|{x.quarter}|{mode}'
            pos=set().union(*(sp for _,_,sp in connected))&risk if connected else set()
            audit.append(dict(pairid=pairid,series=ts,year=x.year,quarter=x.quarter,mode=mode,region=x.region,source=x.source,river_block=block,prior_pair=prior,prior_series=ts in old_series,fresh_block=fresh_block,risk=len(risk),root_matched=root_match,observed=len(obs),donor_snapped=len(snapobs),same_reach=len(same),connected=len(connected),positive_risk=len(pos)))
            if not connected:continue
            nodes=set()
            for u,d,sp in connected:
                rid=mapped[u];km,chain=path[rid];rr=[int(ids[k]) for k in chain]
                nodes.update(rr)
                edges.append(dict(pairid=pairid,donor_series=u,donor_reach=int(ids[rid]),geo_km=d,network_km=km,hops=len(chain)-1,path=';'.join(map(str,rr))))
            union.update(nodes);need.update(nodes)
            req.update((r,m) for r in nodes for m in months)
            pairframe.append(dict(pairid=pairid,series=ts,year=x.year,quarter=x.quarter,mode=mode,region=x.region,source=x.source,river_block=block,prior_pair=prior,prior_series=ts in old_series,fresh_block=fresh_block,root_reach=int(ids[root]),months=';'.join(months),risk=len(risk),positive_risk=len(pos),nodes=len(nodes)))
    if union:used[ts]=union
ad=pd.DataFrame(audit);ep=pd.DataFrame(edges);pf=pd.DataFrame(pairframe)
ad.to_csv(o/'audit.csv',index=False);ep.to_csv(o/'donors.csv',index=False);pf.to_csv(o/'pairs.csv',index=False)
assert len(pf)>0 and pf.pairid.is_unique and not ep.duplicated(['pairid','donor_series']).any()
# Only path nodes require imagery. Exact same three geometry sample fractions as prior acquisition.
need_arr=np.array(sorted(need),dtype=np.int64);points=[];seen=set()
for f in files:
    a=pd.read_parquet(f,columns=['HYRIV_ID']);take=a.HYRIV_ID.isin(need_arr)&~a.HYRIV_ID.isin(seen)
    if not take.any():continue
    g=gpd.read_parquet(f,columns=['HYRIV_ID','geometry']).loc[take]
    assert g.crs.to_epsg()==4326
    for k,frac in enumerate([.25,.5,.75]):
        pt=shapely.line_interpolate_point(g.geometry.to_numpy(),frac,normalized=True)
        for r,lon,lat in zip(g.HYRIV_ID,shapely.get_x(pt),shapely.get_y(pt)):
            x=int(np.floor(lon/10)*10);y=int(np.ceil(lat/10)*10)
            tile=f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}"
            points.append((int(r),k,float(lon),float(lat),tile))
    seen.update(map(int,g.HYRIV_ID))
assert seen==need
pd.DataFrame({'reach_id':need_arr,'length_km':length[np.searchsorted(ids,need_arr)]}).to_csv(o/'reach_lengths.csv',index=False)
pts=pd.DataFrame(points,columns=['reach_id','point','lon','lat','tile']);assert not pts.duplicated(['reach_id','point']).any()
pts.to_csv(o/'reach_points.csv',index=False)
r=pd.DataFrame(sorted(req),columns=['reach_id','month']);r.to_csv(o/'reach_months.csv',index=False)
prior=pd.read_csv('network_states/reach_states.csv')
# Reuse only complete tile coverage with same original sampler and state rule.
reuse=r.merge(prior,on=['reach_id','month'],how='inner');reuse=reuse[reuse.tiles.eq(reuse.expected_tiles)&reuse.total.gt(0)]
reuse.to_csv(o/'reused_states.csv',index=False)
new=r.merge(reuse[['reach_id','month']],on=['reach_id','month'],how='left',indicator=True);new=new[new._merge.eq('left_only')].drop(columns='_merge')
requests=new.merge(pts[['reach_id','tile']].drop_duplicates(),on='reach_id',validate='many_to_many')
requests.to_csv(o/'requests.csv',index=False)
# Partition tile-month requests into equally sized deterministic groups (including heavy tiles).
tm=requests.groupby(['tile','month']).size().rename('n').reset_index().sort_values(['n','tile','month'],ascending=[False,True,True])
load=[0]*48;shards=[]
for z in tm.itertuples(index=False):
    k=int(np.argmin(load));shards.append(k);load[k]+=int(z.n)
tm['shard']=shards;tm.to_csv(o/'tile_manifest.csv',index=False)
report=[]
for (mode,region),g in ad.groupby(['mode','region']):
    t=g[g.connected.gt(0)]
    report.append(dict(mode=mode,region=region,target_pairs=len(g),root_matched=int(g.root_matched.sum()),observed=int(g.observed.gt(0).sum()),donor_snapped=int(g.donor_snapped.gt(0).sum()),connected=len(t),prior_pairs=int(t.prior_pair.sum()),new_pairs=int((~t.prior_pair).sum()),fresh_block_pairs=int(t.fresh_block.sum()),blocks=t.river_block.nunique(),risk=int(t.risk.sum()),positive_risk=int(t.positive_risk.sum())))
s=dict(graph_nodes=n,graph_edges=graph_edge_count,pairs=len(pf),donor_links=len(ep),reaches=len(need),reach_months=len(r),reused=len(reuse),new_reach_months=len(new),tile_months=len(tm),max_shard_requests=max(load),by_region=report,hops_gt4=int((ep.hops>4).sum()),max_hops=int(ep.hops.max()),max_km=float(ep.network_km.max()),scope='Underlying basin-clipped RiverATLAS artifact; paths may cross retained partitions, but absent reaches not reconstructed. Same-reach donors excluded. Full post-donor-quarter to pre-outcome-quarter monthly window; survey dates within quarter unknown. Fresh blocks relative to prior 1430 pair analysis.')
(o/'summary.json').write_text(json.dumps(s,indent=2,default=lambda x:x.item()));print('CORRIDOR_FRAME '+json.dumps(s,default=lambda x:x.item()),flush=True)
