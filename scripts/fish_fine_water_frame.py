"""Outcome-blind stratified 100 m sampling pilot within real root reach geometry."""
from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd,geopandas as gpd
from shapely.geometry import Point
from shapely.ops import transform,linemerge
from pyproj import CRS,Transformer
o=Path('fine_frame');o.mkdir(exist_ok=True)
p=pd.read_csv('coarse_frame/pairs.csv',dtype={'series':str})
v=pd.read_csv('coarse_results/coverage.csv')
p=p.merge(v[['pairid','eligible']],on='pairid',validate='one_to_one')
p=p[p.eligible&p['mode'].eq('recent')].copy()
p['order']=p.pairid.map(lambda a:hashlib.sha256(('fine100-pilot-v1|'+a).encode()).hexdigest())
p=p.sort_values('order').drop_duplicates('root_reach').groupby('region',sort=True).head(12)
snap=pd.read_csv('station_network/station_snap.csv',dtype={'series':str}).set_index('series')
need=set(p.root_reach);geom={}
for f in Path('river_shards').glob('**/reach/*.parquet'):
    a=pd.read_parquet(f,columns=['HYRIV_ID']);take=a.HYRIV_ID.isin(need-set(geom))
    if not take.any():continue
    g=gpd.read_parquet(f,columns=['HYRIV_ID','geometry']).loc[take]
    assert g.crs.to_epsg()==4326
    for q in g.itertuples(index=False):geom[int(q.HYRIV_ID)]=q.geometry
    if set(geom)==need:break
assert set(geom)==need
rows=[];req=[];ledger=[]
for x in p.itertuples(index=False):
    z=snap.loc[x.series];lat=float(z.lat);lon=float(z.lon)
    proj=CRS.from_proj4(f'+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs')
    F=Transformer.from_crs(4326,proj,always_xy=True).transform;B=Transformer.from_crs(proj,4326,always_xy=True).transform
    line=transform(F,geom[int(x.root_reach)])
    if line.geom_type=='MultiLineString':line=linemerge(line)
    if line.geom_type!='LineString':
        ledger.append(dict(pairid=x.pairid,status='MULTIPART_UNCONNECTED'));continue
    at=line.project(Point(0,0));distance=line.distance(Point(0,0))
    offsets=[a for a in range(-1000,1001,100) if 0<=at+a<=line.length]
    for off in offsets:
        pt=transform(B,line.interpolate(at+off));sid=len(rows)+1;xx=int(np.floor(pt.x/10)*10);yy=int(np.ceil(pt.y/10)*10)
        tile=f"{abs(yy)}{'N' if yy>=0 else 'S'}_{abs(xx)}{'E' if xx>=0 else 'W'}"
        rows.append(dict(reach_id=sid,point=0,lon=pt.x,lat=pt.y,tile=tile,original_reach=int(x.root_reach),pairid=x.pairid,region=x.region,offset_m=off,snap_distance_m=distance))
        for month in x.months.split(';'):req.append(dict(reach_id=sid,tile=tile,month=month))
    ledger.append(dict(pairid=x.pairid,status='OK',points=len(offsets),root_length_m=line.length,snap_distance_m=distance))
q=pd.DataFrame(rows);r=pd.DataFrame(req);q.to_csv(o/'reach_points.csv',index=False);r.to_csv(o/'requests.csv',index=False);pd.DataFrame(ledger).to_csv(o/'geometry_ledger.csv',index=False)
m=r.groupby(['tile','month']).size().rename('n').reset_index().sort_values(['n','tile','month'],ascending=[False,True,True]);load=[0]*8;sh=[]
for x in m.itertuples(index=False):
    k=int(np.argmin(load));sh.append(k);load[k]+=x.n
m['shard']=sh;m.to_csv(o/'tile_manifest.csv',index=False)
print('FINE_FRAME '+json.dumps(dict(selected=len(p),sampled=int(q.pairid.nunique()),points=len(q),point_months=len(r),tile_months=len(m),regions=q.groupby('region').pairid.nunique().to_dict())),flush=True)
