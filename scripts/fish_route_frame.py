"""Freeze shortest refuge routes from verified RiverATLAS before reading route water history."""
from pathlib import Path
import json
import geopandas as gpd,numpy as np,pandas as pd,shapely
from pyproj import CRS,Transformer
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from fish_habitat_amount import C,safe

files=list(Path("chronology_shards").glob("**/monthly.csv"));assert len(files)==24
keep={0,1,2,3,4,5,6,7,8,9,10,11,12,15,17,19}
months=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
q=pd.read_csv("gsw_all/basin_water_occurrence.csv");q=q[q.status.eq("QUALIFIED")];assert len(q)==3103
bid={v:i for i,v in enumerate(sorted(q.basin.unique()))}
sources=[json.loads(f.read_text()) for f in Path("river_shards").glob("**/source.json")];assert len(sources)==1 and sources[0]["source_reaches"]==8477883 and sources[0]["all_positive_downstream_ids_resolved"]
reaches={}
for p in Path("river_shards").glob("**/reach/*.parquet"):reaches.setdefault(int(p.stem.split("_")[0]),[]).append(p)
def qualified(g):
    for h in [2,3,6]:g=g[(g[f"dry{h}_n"]>=12)&(g[f"wet{h}_n"]>=12)&(g[f"dry{h}_draws"]>=3)&(g[f"wet{h}_draws"]>=3)]
    return g.copy()
def derive(g,fs,cohort):
    s=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True);p=pd.concat([pd.read_csv(f.parent/"selected.csv") for f in fs],ignore_index=True)
    assert not s.duplicated(["basin","draw","month"]).any() and not p.duplicated(["basin","draw"]).any()
    s=s[s.basin.isin(g.basin)].copy();s["wet"]=s.state.map({1:0.,2:1.})
    a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months);p=p.set_index(["basin","draw"])
    for basin,h in a.groupby(level=0):
        v=h.to_numpy();q=np.isfinite(v).sum(1)>=12;v=v[q];ll=p.loc[h.index].iloc[np.flatnonzero(q)]
        fs0=reaches.get(bid[basin],[])
        if not fs0 or len(ll)<2:continue
        r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f) for f in fs0],ignore_index=True),geometry="geometry",crs="EPSG:4326").sort_values("HYRIV_ID").reset_index(drop=True)
        assert r.HYRIV_ID.is_unique and r.LENGTH_KM.ge(0).all()
        lon,lat=ll.lon.to_numpy(),ll.lat.to_numpy();theta=np.deg2rad(lon);lon0=float(np.rad2deg(np.arctan2(np.sin(theta).mean(),np.cos(theta).mean())));lat0=float(lat.mean())
        crs=CRS.from_proj4(f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +datum=WGS84 +units=m +no_defs")
        tree=shapely.STRtree(r.to_crs(crs).geometry.to_numpy());tx,ty=Transformer.from_crs("EPSG:4326",crs,always_xy=True).transform(lon,lat)
        ij,ds=tree.query_nearest(shapely.points(tx,ty),max_distance=1500,return_distance=True,all_matches=False)
        rr=np.full(len(v),-1,dtype=int);rr[ij[0]]=ij[1]
        stable=ll.long_occurrence.to_numpy()>=90;si=np.flatnonzero(stable&(rr>=0));di=np.flatnonzero(~stable&(rr>=0))
        if not len(si) or not len(di):continue
        ids=r.HYRIV_ID.to_numpy(np.int64);down=r.NEXT_DOWN.to_numpy(np.int64);length=r.LENGTH_KM.to_numpy(float)
        ix=np.searchsorted(ids,down);j=np.minimum(ix,len(ids)-1);ok=(ix<len(ids))&(down!=0)&(ids[j]==down)&(np.arange(len(ids))!=j);i=np.flatnonzero(ok);j=j[ok]
        graph=csr_matrix((np.maximum(.001,(length[i]+length[j])/2),(i,j)),shape=(len(ids),len(ids)))
        roots,inv=np.unique(rr[si],return_inverse=True)
        # Process one stable root at a time rather than materializing global all-pairs.
        best=np.full(len(di),np.inf);paths=[None]*len(di);st=[None]*len(di)
        for root in roots:
            d,pre=dijkstra(graph,directed=False,indices=int(root),limit=20,return_predecessors=True)
            for k,idx in enumerate(di):
                target=rr[idx]
                if target==root or not d[target]<best[k]:continue
                path=[int(target)]
                while path[-1]!=root:
                    prev=int(pre[path[-1]])
                    assert prev>=0 and prev not in path
                    path.append(prev)
                best[k]=d[target];paths[k]=path;st[k]=si[np.flatnonzero(rr[si]==root)[0]]
        for k,idx in enumerate(di):
            if paths[k] is None:continue
            path=paths[k];sid=st[k];pid=f"{cohort}:{basin}:{ll.index[idx][1]}"
            route.append((cohort,basin,pid,len(path),best[k],len(si),len(di),len(ll),int(np.isfinite(best).sum())))
            for m,x,y in zip(months,v[idx],v[sid]):endpoints.append((pid,m,x,y))
            for order,j in enumerate(path):
                reach=int(ids[j]);members.append((pid,basin,reach,order,float(length[j])))
                key=(basin,reach)
                if key in done:continue
                done.add(key)
                geom=r.geometry.iloc[j]
                # Three fixed checkpoints, with denser coverage for long reaches.
                n=max(3,int(np.ceil(length[j]/1.0)))
                for t in range(n):
                    pt=shapely.line_interpolate_point(geom,(t+.5)/n,normalized=True)
                    x=(pt.x+180)%360-180;y=pt.y
                    if not np.isfinite(x+y):continue
                    X=int(np.floor(x/10)*10);Y=int(np.ceil(y/10)*10)
                    tile=f"{abs(X)}{'W' if X<0 else 'E'}_{abs(Y)}{'S' if Y<0 else 'N'}"
                    points.append((basin,len(points),reach,t,x,y,tile))
route=[];members=[];points=[];endpoints=[];done=set()
z=qualified(pd.read_csv("spell_input/full_spell_panel.csv"));e=qualified(pd.read_csv("spell_input/early_spell_panel.csv"));assert len(z)==541 and len(e)==365
derive(z,files,"full");derive(e,[p for p in files if int(p.parent.name.rsplit("-",1)[1]) in keep],"early")
o=Path("route_frame");o.mkdir(exist_ok=True)
for name,data,cols in [
 ("paths",route,["cohort","basin","path","n_reach","distance","stable_draws","dynamic_draws","observed_draws","reachable_draws"]),
 ("members",members,["path","basin","reach_id","order","length"]),
 ("points",points,["basin","node","reach_id","point","lon","lat","tile"]),
 ("endpoints",endpoints,["path","month","dynamic_wet","stable_wet"])]:
    pd.DataFrame(data,columns=cols).to_csv(o/(name+".csv"),index=False)
print("ROUTE_FRAME "+json.dumps({"paths":len(route),"full_basins":len({x[1] for x in route if x[0]=="full"}),"early_basins":len({x[1] for x in route if x[0]=="early"}),"reaches":len(done),"checkpoints":len(points),"tiles":len({p[-1] for p in points})}),flush=True)
assert len(points)>0
