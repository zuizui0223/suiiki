"""Compare same-cell straight-line and HydroRIVERS graph proximity to high-occurrence water.
Reach-center graph distances are approximations; no seasonal passability or barriers are inferred.
"""
import json
from pathlib import Path
import geopandas as gpd,numpy as np,pandas as pd,shapely,statsmodels.api as sm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from pyproj import CRS,Transformer
o=Path("river_agent");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
a=pd.read_csv("water_network/network_integrated_panel.csv")
assert a.basin.is_unique and len(a)==2530
q=pd.read_csv("gsw_all/basin_water_occurrence.csv");q=q[q.status.eq("QUALIFIED")];assert len(q)==3103
bid={v:i for i,v in enumerate(sorted(q.basin.unique()))}
files=list(Path("water_shards").glob("**/parts.csv"));assert len(files)==24
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert len(p)==3980 and p.status.eq("OK").all() and not p.duplicated(["basin","key"]).any()
cells=list(Path("water_shards").glob("**/cells/*.npz"));lookup={f.name:f for f in cells}
assert len(lookup)==len(cells)==len(p)
sources=[json.loads(f.read_text()) for f in Path("river_shards").glob("**/source.json")]
assert len(sources)==1 and sources[0]["region"]=="global" and sources[0]["source_reaches"]==8477883 and sources[0]["all_positive_downstream_ids_resolved"]
reaches={}
for f in Path("river_shards").glob("**/reach/*.parquet"):reaches.setdefault(int(f.stem.split("_")[0]),[]).append(f)
def lonlat(ids):
    return (ids%36000+.5)/100-180,(ids//36000+.5)/100-90
def sphere(lon,lat):
    lon=np.deg2rad(lon);lat=np.deg2rad(lat)
    return np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))
def network_dist(ids,down,length,roots):
    assert np.all(ids[1:]>ids[:-1])
    ix=np.searchsorted(ids,down);j=np.minimum(ix,len(ids)-1)
    ok=(ix<len(ids))&(down!=0)&(ids[j]==down)&(np.arange(len(ids))!=j)
    i=np.flatnonzero(ok);j=j[ok]
    weights=np.maximum(.001,(length[i]+length[j])/2)
    graph=csr_matrix((weights,(i,j)),shape=(len(ids),len(ids)))
    dist=dijkstra(graph,directed=False,indices=np.unique(roots),min_only=True)
    return dist,int(ok.sum()),int(((down>0)&~ok).sum())
def snap(r,ids):
    lon,lat=lonlat(ids);z=sphere(lon,lat).mean(axis=0)
    lon0=float(np.rad2deg(np.arctan2(z[1],z[0])));lat0=float(np.rad2deg(np.arctan2(z[2],np.hypot(z[0],z[1]))))
    crs=CRS.from_proj4(f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +datum=WGS84 +units=m +no_defs")
    tree=shapely.STRtree(r.to_crs(crs).geometry.to_numpy())
    tx,ty=Transformer.from_crs("EPSG:4326",crs,always_xy=True).transform(lon,lat)
    reach=np.full(len(ids),-1,np.int64);distance=np.full(len(ids),np.inf)
    for i in range(0,len(ids),100000):
        pts=shapely.points(tx[i:i+100000],ty[i:i+100000])
        ij,ds=tree.query_nearest(pts,max_distance=1500,return_distance=True,all_matches=False)
        reach[i+ij[0]]=ij[1];distance[i+ij[0]]=ds
    return reach,distance
# Fixed local geographic window, retaining all observed-supported reaches and their original NEXT_DOWN edges.
def window(u,hi,lo,reach,ids,down,length,H,L):
    xx=u%36000;yy=u//36000
    anchors=np.argsort(-lo,kind="stable")[:20]
    for i in anchors:
        if reach[i]<0 or lo[i]<=0:continue
        dx=(xx-xx[i]+18000)%36000-18000;dy=yy-yy[i]
        mask=(dx>=-16)&(dx<16)&(dy>=-16)&(dy<16)&(reach>=0)
        node=np.unique(reach[mask])
        if len(node)>512:
            v=np.flatnonzero(mask)
            order=v[np.argsort(dx[v]**2+dy[v]**2,kind="stable")]
            _,first=np.unique(reach[order],return_index=True)
            node=np.sort(reach[order[np.sort(first)[:512]]])
        if len(node)<20 or (H[node]>0).sum()<5 or (H[node]==0).sum()<5:continue
        rid=ids[node];nd=down[node];j=np.searchsorted(rid,nd);jj=np.minimum(j,len(rid)-1)
        ok=(j<len(rid))&(nd>0)&(rid[jj]==nd)&(np.arange(len(node))!=jj)
        src=np.flatnonzero(ok);dst=jj[ok];w=np.maximum(.001,(length[node[src]]+length[node[dst]])/2)
        if len(src)<10:continue
        return node,src,dst,w
    return None
rows=[];selected=[]
for k,(basin,g) in enumerate(p[p.basin.isin(a.basin)].groupby("basin")):
    fs=reaches.get(bid[basin],[]);assert fs
    r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f) for f in fs],ignore_index=True),geometry="geometry",crs="EPSG:4326")
    r=r.sort_values("HYRIV_ID").reset_index(drop=True);assert r.HYRIV_ID.is_unique
    ids=[];hi=[];lo=[]
    for v in g.itertuples():
        with np.load(lookup[v.cell_file],allow_pickle=False) as t:ids.append(t["ids"]);hi.append(t["stable"]);lo.append(t["dynamic"])
    u,ix=np.unique(np.concatenate(ids),return_inverse=True);hi=np.bincount(ix,weights=np.concatenate(hi),minlength=len(u));lo=np.bincount(ix,weights=np.concatenate(lo),minlength=len(u))
    reach,ds=snap(r,u);valid=reach>=0
    covh=hi[valid].sum()/hi.sum();covl=lo[valid].sum()/lo.sum()
    orig=a.loc[a.basin.eq(basin)].iloc[0]
    assert np.isclose(covh,orig.stable_snap_coverage,atol=1e-8) and np.isclose(covl,orig.dynamic_snap_coverage,atol=1e-8)
    H=np.bincount(reach[valid],weights=hi[valid],minlength=len(r));L=np.bincount(reach[valid],weights=lo[valid],minlength=len(r))
    rid=r.HYRIV_ID.to_numpy(np.int64);down=r.NEXT_DOWN.to_numpy(np.int64);length=r.LENGTH_KM.to_numpy(float)
    # Unmapped reaches are not assumed dry. They are excluded from this supported subgraph.
    z=window(u,hi,lo,reach,rid,down,length,H,L)
    rec={"basin":basin,"mapped_reaches":int(((H+L)>0).sum()),"stable_mapped_reaches":int((H>0).sum()),"eligible":z is not None}
    if z is not None:
        node,i,j,w=z;name=f"river_{k}.npz"
        np.savez_compressed(d/name,ids=rid[node],stable=H[node],dynamic=L[node],edges=np.column_stack((i,j)),edge_km=w)
        item={"basin":basin,"region":orig.region,"file":name,"nodes":len(node),"edges":len(i),"stable_nodes":int((H[node]>0).sum())}
        rec.update(item);selected.append(item)
    rows.append(rec)
    if (k+1)%100==0:print("RIVER_AGENT_PREP_PROGRESS "+json.dumps({"basins":k+1,"eligible":len(selected)}),flush=True)
assert len(rows)==2530
pd.DataFrame(rows).to_csv(o/"eligibility.csv",index=False)
(d/"manifest.json").write_text(json.dumps({"scope":"Actual RiverATLAS NEXT_DOWN edges, GSW-supported reaches only, undirected, reach midpoint lengths. Fixed local 32x32-cell window with <=512 reaches, >=20 nodes and >=10 edges. Unmapped reaches excluded, not declared dry. Temporal schedules hypothetical.","landscapes":selected},indent=2,allow_nan=False)+"\n")
print("RIVER_AGENT_PREP "+json.dumps({"basins":len(rows),"eligible_windows":len(selected),"regions":pd.DataFrame(selected).region.value_counts().astype(int).to_dict() if selected else {}},allow_nan=False),flush=True)
