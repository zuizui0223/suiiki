"""Map repeated fish stations to verified RiverATLAS geometries, and build local reach networks."""
import json
from pathlib import Path
from collections import defaultdict,deque
import numpy as np,pandas as pd,geopandas as gpd,shapely
from shapely.affinity import scale
o=Path("bio_network");o.mkdir(exist_ok=True);d=o/"networks";d.mkdir(exist_ok=True)
p=pd.read_csv("bio_frame/station_basin_candidates.csv",dtype={"series":str});p=p[p.basin.notna()].reset_index(drop=True);assert len(p)>0 and p.series.is_unique
source=[json.loads(f.read_text()) for f in Path("river_shards").glob("**/source.json")]
assert len(source)==1 and source[0]["source_reaches"]==8477883 and source[0]["all_positive_downstream_ids_resolved"]
files=sorted(Path("river_shards").glob("**/reach/*.parquet"));assert files
bybasin=defaultdict(list)
for f in files:bybasin[int(f.stem.split("_")[0])].append(f)
meters=111195.;lat=p.lat.to_numpy();lon=p.lon.to_numpy();xs=meters*np.cos(np.deg2rad(lat));valid=(np.abs(lat)<85)&(np.abs(lon)<179.95)
ix=np.flatnonzero(valid);boxes=shapely.box(lon[ix]-1250/xs[ix],lat[ix]-1250/meters,lon[ix]+1250/xs[ix],lat[ix]+1250/meters)
tree=shapely.STRtree(boxes);pts=shapely.points(lon,lat);hits=defaultdict(dict)
for fi,f in enumerate(files):
    r=gpd.read_parquet(f,columns=["HYRIV_ID","NEXT_DOWN","LENGTH_KM","geometry"]);assert r.crs.to_epsg()==4326
    geom=r.geometry.to_numpy();ij=tree.query(geom,predicate="intersects")
    for a,b in zip(*ij):
        j=int(ix[b]);rid=int(r.HYRIV_ID.iloc[a]);dist=float(pts[j].distance(scale(geom[a],xfact=xs[j],yfact=meters,origin=(lon[j],lat[j]))))
        # scale around station keeps station coordinate fixed, distance is metric.
        if dist<=1250:
            old=hits[j].get(rid)
            if old is None or dist<old[0]:hits[j][rid]=(dist,int(f.stem.split("_")[0]))
    if (fi+1)%500==0:print("STATION_SNAP_PROGRESS "+json.dumps({"files":fi+1,"stations_with_candidates":len(hits)}),flush=True)
rows=[];selected=defaultdict(list)
for j,z in p.iterrows():
    cand=sorted([(dist,rid,bi) for rid,(dist,bi) in hits[j].items()])
    status="NO_REACH_WITHIN_1KM";r={"series":z.series,"lat":z.lat,"lon":z.lon,"candidate_reaches":len(cand)}
    if not valid[j]:status="UNSUPPORTED_COORDINATE"
    elif cand and cand[0][0]<=1000:
        dist,rid,bi=cand[0];second=cand[1][0] if len(cand)>1 else None
        r.update(reach_id=rid,basin_index=bi,distance_m=dist,second_distance_m=second)
        status="AMBIGUOUS" if second is not None and second-dist<250 else "MATCHED"
        if status=="MATCHED":selected[bi].append((z.series,rid))
    r["status"]=status;rows.append(r)
snap=pd.DataFrame(rows);snap.to_csv(o/"station_snap.csv",index=False)
manifest=[];samples=[];nets={}
for bi,stations in selected.items():
    r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f,columns=["HYRIV_ID","NEXT_DOWN","LENGTH_KM","geometry"]) for f in bybasin[bi]],ignore_index=True),geometry="geometry",crs="EPSG:4326").drop_duplicates("HYRIV_ID").set_index("HYRIV_ID")
    adj=defaultdict(set);ids=set(map(int,r.index))
    for i,q in r.iterrows():
        j=int(q.NEXT_DOWN)
        if j in ids and j!=i:adj[int(i)].add(j);adj[j].add(int(i))
    for series,root in stations:
        k=(bi,root)
        if k not in nets:
            dist={root:0};queue=deque([root])
            while queue:
                i=queue.popleft()
                if dist[i]>=4:continue
                for j in sorted(adj[i]):
                    if j not in dist:dist[j]=dist[i]+1;queue.append(j)
            # fixed breadth-first order, station root retained, capped to 128 reaches
            ids2=sorted(dist,key=lambda i:(dist[i],i))[:128];idx={v:i for i,v in enumerate(ids2)}
            ed=[];weights=[]
            for i in ids2:
                j=int(r.loc[i,"NEXT_DOWN"])
                if j in idx and j!=i:ed.append((idx[i],idx[j]));weights.append(max(.001,float(r.loc[i,"LENGTH_KM"]+r.loc[j,"LENGTH_KM"])/2))
            name=f"network_{bi}_{root}.npz";np.savez_compressed(d/name,ids=np.array(ids2,dtype=np.int64),edges=np.asarray(ed,dtype=int).reshape(-1,2),edge_km=np.asarray(weights,dtype=float),root=idx[root])
            geom=r.loc[ids2].geometry.to_numpy()
            for point,frac in enumerate([.25,.5,.75]):
                a=shapely.line_interpolate_point(geom,frac,normalized=True)
                for j,rid in enumerate(ids2):samples.append((name,j,rid,point,float(shapely.get_x(a[j])),float(shapely.get_y(a[j]))))
            nets[k]={"file":name,"nodes":len(ids2),"edges":len(ed),"root_reach":root}
        manifest.append({"series":series,**nets[k]})
pd.DataFrame(samples,columns=["network","node","reach_id","point","lon","lat"]).to_csv(o/"reach_points.csv",index=False)
(d/"manifest.json").write_text(json.dumps({"scope":"Nearest unambiguous line among verified basin-clipped RiverATLAS reaches; <=1 km, >=250 m competing-reach margin. Local graph up to four reach hops in same source basin; not verified fish position or passability.","stations":manifest}))
summary={"stations":len(p),"snap_status":snap.status.value_counts().to_dict(),"unique_networks":len(nets),"network_stations":len(manifest),"stations_with_10_nodes":sum(z["nodes"]>=10 for z in manifest),"sample_points":len(samples)}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("BIO_RIVER_NETWORK "+json.dumps(summary),flush=True)
