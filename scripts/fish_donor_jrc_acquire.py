"""JRC GSW historical VER5-0 / v1.5 monthly pixel classifications on frozen donor-corridor geometry.
No fish outcomes used. Same three reach points and 3x3 neighborhood as GLAD.
0=no observation, 1=non-water, 2=water. Never treat no observation as dry.
"""
import argparse,json,re
from pathlib import Path
import numpy as np,pandas as pd,rasterio
from rasterio.windows import Window
a=argparse.ArgumentParser();a.add_argument('--pilot',action='store_true');a.add_argument('--shard',type=int,default=0);a=a.parse_args()
o=Path('jrc_obs');o.mkdir(exist_ok=True)
p=pd.read_csv('corridor_frame/reach_months.csv')
pts=pd.read_csv('corridor_frame/reach_points.csv')
req=p.merge(pts[['reach_id','tile']].drop_duplicates(),on='reach_id',validate='many_to_many')
m=req.groupby(['tile','month']).size().rename('n').reset_index().sort_values(['n','tile','month'],ascending=[False,True,True])
loads=[0]*32;sh=[]
for r in m.itertuples(index=False):
    k=int(np.argmin(loads));sh.append(k);loads[k]+=r.n
m['shard']=sh
if a.pilot:
    # Spread across longitude/latitude tiles and choose oldest/newest dates.
    sel=m.sort_values('month').groupby('tile').agg(lo=('month','first'),hi=('month','last')).reset_index()
    sel=sel.iloc[np.unique(np.linspace(0,len(sel)-1,min(8,len(sel)),dtype=int))]
    keys={(r.tile,mo) for r in sel.itertuples(index=False) for mo in [r.lo,r.hi]}
    m=m[m.apply(lambda r:(r.tile,r.month) in keys,axis=1)]
else:m=m[m.shard.eq(a.shard)]
rows=[];ledger=[]
def tile_bounds(t):
    z=re.fullmatch(r'(\d+)([NS])_(\d+)([EW])',t);assert z,t
    y=int(z[1])*(-1 if z[2]=='S' else 1);x=int(z[3])*(-1 if z[4]=='W' else 1)
    return x,y
def candidates(t,month):
    x,y=tile_bounds(t);label=f"{abs(x)}{'E' if x>=0 else 'W'}_{abs(y)}{'N' if y>=0 else 'S'}";year=int(month[:4])
    name=f'monthlyhistory_{label}_v1_5_{month}.tif'
    rel=f'{year}/{month}/{name}'
    if year<=2021:
        # JRC historical VER5-0 uses global pixel offsets from (-180,80).
        oy=(80-y)*4000;ox=(x+180)*4000
        if oy<0 or ox<0:return []
        stem=f'{oy:010d}-{ox:010d}.tif'
        file=stem if year==2021 else f'{month}-{stem}'
        rel=f'{year}/{month}/{file}'
        urls=['https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GSWE/MonthlyHistory/VER5-0/tiles/'+rel]
        if year>=2017:urls.insert(0,'https://data.source.coop/epoch/jrc-global-surface-water-monthly/tiles/'+rel)
    else:
        urls=['https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/download2024/monthlyhistory/VER1-5/'+rel]
        if 2022<=year<=2024:urls.append('https://data.source.coop/epoch/jrc-global-surface-water-monthly/v1_5/'+rel)
    return urls
def sample(uri,w,t):
    x,y=tile_bounds(t)
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',GDAL_HTTP_TIMEOUT='35',GDAL_HTTP_MAX_RETRY='1',GDAL_CACHEMAX=64*1024*1024):
        with rasterio.open('/vsicurl/'+uri) as src:
            assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=='uint8'
            assert np.max(np.abs(np.array(src.bounds)-[x,y-10,x+10,y]))<.001,src.bounds
            assert .0001<src.transform.a<.001 and .0001<-src.transform.e<.001
            rr,cc=rasterio.transform.rowcol(src.transform,w.lon.to_numpy(),w.lat.to_numpy());rr=np.asarray(rr,int);cc=np.asarray(cc,int)
            pix=pd.concat([pd.DataFrame({'reach_id':w.reach_id.to_numpy(),'row':rr+dr,'col':cc+dc}) for dr in [-1,0,1] for dc in [-1,0,1]],ignore_index=True).drop_duplicates(['reach_id','row','col'])
            pix['val']=0;bh,bw=src.block_shapes[0]
            valid=pix.row.between(0,src.height-1)&pix.col.between(0,src.width-1)
            for (br,bc),g in pix[valid].groupby([pix.loc[valid,'row']//bh,pix.loc[valid,'col']//bw],sort=False):
                r=int(br*bh);c=int(bc*bw);z=src.read(1,window=Window(c,r,min(bw,src.width-c),min(bh,src.height-r)))
                val=z[g.row.to_numpy()-r,g.col.to_numpy()-c];assert np.isin(val,[0,1,2]).all()
                pix.loc[g.index,'val']=val
            pix['valid']=pix.val.ne(0);pix['wet']=pix.val.eq(2);pix['total']=1
            return pix.groupby('reach_id')[['valid','wet','total']].sum().reset_index()
for r in m.itertuples(index=False):
    z={'tile':r.tile,'month':r.month,'status':'ERROR','errors':[]}
    if not '1984_03'<=r.month<='2024_12':z['status']='OUTSIDE_PERIOD'
    else:
        ids=req.loc[req.tile.eq(r.tile)&req.month.eq(r.month),'reach_id']
        w=pts[pts.tile.eq(r.tile)&pts.reach_id.isin(ids)]
        assert w.reach_id.nunique()==r.n
        for uri in candidates(r.tile,r.month):
            try:
                t=sample(uri,w,r.tile);assert len(t)==r.n
                t['tile']=r.tile;t['month']=r.month;rows.extend(t.to_dict('records'))
                z.update(status='OK',url=uri,edition='VER5-0' if int(r.month[:4])<=2021 else 'V1.5',rows=len(t));break
            except Exception as e:z['errors'].append(str(e)[:400])
    ledger.append(z)
    if a.pilot or len(ledger)%25==0:print('JRC_TILE',json.dumps(z),flush=True)
pd.DataFrame(rows,columns=['reach_id','valid','wet','total','tile','month']).to_csv(o/'observations.csv',index=False)
(o/'ledger.json').write_text(json.dumps(ledger))
s=dict(pilot=a.pilot,shard=a.shard,requests=len(m),ok=sum(z['status']=='OK' for z in ledger),rows=len(rows),codes={k:sum(z['status']==k for z in ledger) for k in ['OK','ERROR','OUTSIDE_PERIOD']})
print('JRC_REACH_SHARD '+json.dumps(s),flush=True)
if a.pilot:assert s['ok']>=2 and s['rows']>0,'JRC monthly data access not established'
