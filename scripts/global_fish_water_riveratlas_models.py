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
o=Path("water_network");o.mkdir(exist_ok=True)
a=pd.read_csv("water_refuge/refuge_integrated_panel.csv")
assert a.basin.is_unique and len(a)==2951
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
rows=[]
for basin,g in p[p.basin.isin(a.basin)].groupby("basin"):
    rec={"basin":basin};fs=reaches.get(bid[basin],[])
    if not fs:rec["status"]="NO_REACHES";rows.append(rec);continue
    r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f) for f in fs],ignore_index=True),geometry="geometry",crs="EPSG:4326")
    r=r.sort_values("HYRIV_ID").reset_index(drop=True);assert r.HYRIV_ID.is_unique and r.LENGTH_KM.ge(0).all()
    rec.update(reaches=len(r),river_length_km=float(r.LENGTH_KM.sum()))
    ids=[];hi=[];lo=[]
    for v in g.itertuples():
        with np.load(lookup[v.cell_file],allow_pickle=False) as t:
            ids.append(t["ids"]);hi.append(t["stable"]);lo.append(t["dynamic"])
    ids=np.concatenate(ids);hi=np.concatenate(hi);lo=np.concatenate(lo)
    u,ix=np.unique(ids,return_inverse=True);hi=np.bincount(ix,weights=hi,minlength=len(u));lo=np.bincount(ix,weights=lo,minlength=len(u))
    assert hi.sum()>0 and lo.sum()>0
    assert np.isclose(hi.sum(),g.stable.sum(),rtol=1e-7) and np.isclose(lo.sum(),g.dynamic.sum(),rtol=1e-7)
    reach,ds=snap(r,u);h=(hi>0)&(reach>=0);l=(lo>0)&(reach>=0)
    rec.update(stable_snap_coverage=float(hi[h].sum()/hi.sum()),dynamic_snap_coverage=float(lo[l].sum()/lo.sum()))
    if not h.any() or not l.any():rec["status"]="NO_PAIRED_REACH_SUPPORT";rows.append(rec);continue
    dist,edges,missing=network_dist(r.HYRIV_ID.to_numpy(np.int64),r.NEXT_DOWN.to_numpy(np.int64),r.LENGTH_KM.to_numpy(float),reach[h])
    net=dist[reach[l]];z=sphere(*lonlat(u));chord=cKDTree(z[h]).query(z[l],k=1)[0];straight=2*6371.00718*np.arcsin(np.clip(chord/2,0,1))
    w=lo[l]/lo[l].sum()
    rec.update(graph_edges=edges,downstream_links_missing=missing,unconnected_share=float(w[~np.isfinite(net)].sum()),graph_far20=float(w[net>20].sum()),straight_far20=float(w[straight>20].sum()),graph_far10=float(w[net>10].sum()),straight_far10=float(w[straight>10].sum()),graph_far50=float(w[net>50].sum()),straight_far50=float(w[straight>50].sum()),mean_snap_km=float(w@ds[l]/1000))
    rec["status"]="QUALIFIED" if min(rec["stable_snap_coverage"],rec["dynamic_snap_coverage"])>=.5 else "LOW_SNAP_COVERAGE"
    rows.append(rec)
s=pd.DataFrame(rows);s.to_csv(o/"basin_network_metrics.csv",index=False)
x=a.merge(s[s.status.eq("QUALIFIED")].drop(columns="status"),on="basin",validate="one_to_one")
x["log_river_density"]=np.log1p(x.river_length_km/x.area_km2)
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","occurrence_instability","dynamic_share","log_river_density","stable_snap_coverage","dynamic_snap_coverage"]
def complete(x,y,cols):
    x=x.dropna(subset=cols+[y,"region","block","block_region"]).copy()
    return x[np.isfinite(x[cols+[y]]).all(axis=1)]
def model(x,y,predictors,controls,group="region"):
    cols=predictors+controls;x=complete(x,y,cols)
    if group=="block_region":x=x[x.groupby(group)[group].transform("size").ge(3)].copy()
    r={"n":len(x),"blocks":int(x.block.nunique()),"regions":x.region.value_counts().astype(int).to_dict(),"fixed_groups":int(x[group].nunique())}
    if len(x)<60 or x.block.nunique()<10:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    sig=x[cols].std(ddof=0);act=[k for k in cols if sig[k]>1e-12]
    if any(k not in act for k in predictors) or x[y].std(ddof=0)<=1e-12:return {**r,"status":"CONSTANT"}
    X=sm.add_constant(pd.concat([(x[act]-x[act].mean())/sig[act],pd.get_dummies(x[group],drop_first=True,dtype=float)],axis=1),has_constant="add")
    yy=(x[y]-x[y].mean())/x[y].std(ddof=0)
    if len(x)<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**r,"status":"INSUFFICIENT_OR_COLLINEAR_DESIGN","parameters":X.shape[1]}
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":x.block,"use_correction":True,"df_correction":True},use_t=True)
    out={}
    for k in predictors:
        ci=fit.conf_int().loc[k];base=sm.OLS(yy,X.drop(columns=k)).fit()
        out[k]={"beta":float(fit.params[k]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[k]),"delta_r2":float(fit.rsquared-base.rsquared)}
    return {**r,"status":"FIT","parameters":X.shape[1],"terms":out,"r2":float(fit.rsquared)}

y="log_native_species";new=x[~x.prior_gauge_frame].copy()
terms=["graph_far20","straight_far20"]
common=complete(new,y,terms+ctrl)
common=common[common.groupby("block_region").block_region.transform("size").ge(3)].copy()
strict=common[(common.stable_snap_coverage>=.75)&(common.dynamic_snap_coverage>=.75)]
rr=complete(common,y,terms+ctrl+["recurrence_instability"])
rr=rr[rr.groupby("block_region").block_region.transform("size").ge(3)].copy()
result={"primary_local":model(common,y,terms,ctrl,"block_region"),"matched_region":model(common,y,terms,ctrl),"strict_coverage_local":model(strict,y,terms,ctrl,"block_region"),"far10_local":model(common,y,["graph_far10","straight_far10"],ctrl,"block_region"),"far50_local":model(common,y,["graph_far50","straight_far50"],ctrl,"block_region"),"recurrence_matched_local":model(rr,y,terms,ctrl,"block_region"),"recurrence_controlled_local":model(rr,y,terms,ctrl+["recurrence_instability"],"block_region"),"regional":{str(k):model(g,y,terms,ctrl) for k,g in new.groupby("region")}}
summary={"scope":"HydroRIVERS v1.0 line network via author-deposited RiverATLAS v1.0, actual NEXT_DOWN links; reach midpoint assignment to fish basins; approximate reach-center distances, undirected, zero at a refuge-associated reach. Same positive water grid cells as GSW refuge census, snapped within 1.5 km to a reach, requiring >=50% area coverage in both classes; >=75% sensitivity. Primary: dynamic mapped area fraction >20 km via approximate graph or disconnected, conditional on straight-line fraction >20 km to same mapped high-occurrence cells. Network cut at fish basin boundaries, reach midpoint assignments, small streams omitted, no dams or seasonal passability, and high occurrence is a satellite proxy; no realized movement or causal inference. Distance contrasts at 10 and 50 km are exploratory.","source_guide":"https://data.hydrosheds.org/file/technical-documentation/HydroRIVERS_TechDoc_v10.pdf","source_regions":sources,"expected_basins":len(a),"qualified":len(x),"new_qualified":len(new),"basin_status":s.status.value_counts().astype(int).to_dict(),"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
x.to_csv(o/"network_integrated_panel.csv",index=False)
print("WATER_NETWORK_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
