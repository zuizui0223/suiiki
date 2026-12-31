"""Contemporaneous observed endpoints on the verified RiverATLAS graph, not path passability."""
from pathlib import Path
import json
import geopandas as gpd,numpy as np,pandas as pd,shapely
from pyproj import CRS,Transformer
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from fish_habitat_amount import C,safe
from fish_mosaic_eval import evaluate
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
def derive(g,fs):
    s=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True);p=pd.concat([pd.read_csv(f.parent/"selected.csv") for f in fs],ignore_index=True)
    assert not s.duplicated(["basin","draw","month"]).any() and not p.duplicated(["basin","draw"]).any()
    s=s[s.basin.isin(g.basin)].copy();s["wet"]=s.state.map({1:0.,2:1.})
    a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months);p=p.set_index(["basin","draw"]);rows=[]
    for basin,h in a.groupby(level=0):
        rec={"basin":basin,"endpoint_status":"NO_SUPPORT"}
        v=h.to_numpy();q=np.isfinite(v).sum(1)>=12;v=v[q];ll=p.loc[h.index].iloc[np.flatnonzero(q)]
        fs0=reaches.get(bid[basin],[])
        if not fs0:rows.append(rec);continue
        r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f) for f in fs0],ignore_index=True),geometry="geometry",crs="EPSG:4326").sort_values("HYRIV_ID").reset_index(drop=True)
        assert r.HYRIV_ID.is_unique and r.LENGTH_KM.ge(0).all()
        lon,lat=ll.lon.to_numpy(),ll.lat.to_numpy();theta=np.deg2rad(lon);lon0=float(np.rad2deg(np.arctan2(np.sin(theta).mean(),np.cos(theta).mean())));lat0=float(lat.mean())
        crs=CRS.from_proj4(f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +datum=WGS84 +units=m +no_defs")
        tree=shapely.STRtree(r.to_crs(crs).geometry.to_numpy());tx,ty=Transformer.from_crs("EPSG:4326",crs,always_xy=True).transform(lon,lat)
        ij,ds=tree.query_nearest(shapely.points(tx,ty),max_distance=1500,return_distance=True,all_matches=False)
        rr=np.full(len(v),-1,dtype=int);rr[ij[0]]=ij[1]
        stable=ll.long_occurrence.to_numpy()>=90;dynamic=~stable
        si=np.flatnonzero(stable&(rr>=0));di=np.flatnonzero(dynamic&(rr>=0))
        rec.update(stable_draws=int(stable.sum()),dynamic_draws=int(dynamic.sum()),stable_snapped=len(si),dynamic_snapped=len(di))
        if len(si)<2 or len(di)<2:rows.append(rec);continue
        rec["sample_snap_stable"]=len(si)/int(stable.sum());rec["sample_snap_dynamic"]=len(di)/int(dynamic.sum())
        if min(rec["sample_snap_stable"],rec["sample_snap_dynamic"])<.5:rows.append(rec);continue
        ids=r.HYRIV_ID.to_numpy(np.int64);down=r.NEXT_DOWN.to_numpy(np.int64);length=r.LENGTH_KM.to_numpy(float)
        ix=np.searchsorted(ids,down);j=np.minimum(ix,len(ids)-1);ok=(ix<len(ids))&(down!=0)&(ids[j]==down)&(np.arange(len(ids))!=j);i=np.flatnonzero(ok);j=j[ok]
        graph=csr_matrix((np.maximum(.001,(length[i]+length[j])/2),(i,j)),shape=(len(ids),len(ids)))
        roots,inv=np.unique(rr[si],return_inverse=True)
        da=dijkstra(graph,directed=False,indices=roots,limit=20)[:,rr[di]][inv]
        close=np.isfinite(da);reachable=close.any(axis=0)
        rec["sample_static_access"]=float(reachable.mean())
        # Among wet dynamic endpoints with sampled stable endpoint <=20 km: known iff
        # at least one nearby stable endpoint is wet, or all nearby stable endpoints are observed.
        num=den=potential=0
        for k,idx in enumerate(di):
            if not reachable[k]:continue
            s0=v[si[close[:,k]]];w=v[idx]==1;wet=(s0==1).any(axis=0);allobs=np.isfinite(s0).all(axis=0)
            known=w&(wet|allobs);potential+=int(w.sum());den+=int(known.sum());num+=int((w&wet).sum())
        rec.update(endpoint_events=den,potential_events=potential)
        if den>=12 and den>=.5*potential:
            rec.update(endpoint_status="QUALIFIED",endpoint_co_wet=num/den,endpoint_observed_share=den/potential)
        rows.append(rec)
    m=pd.DataFrame(rows);return g.merge(m,on="basin",validate="one_to_one")
z=qualified(pd.read_csv("spell_input/full_spell_panel.csv"));e=qualified(pd.read_csv("spell_input/early_spell_panel.csv"));assert len(z)==541 and len(e)==365
z=derive(z,files);e=derive(e,[p for p in files if int(p.parent.name.rsplit("-",1)[1]) in keep]);out=Path("endpoint_results");out.mkdir(exist_ok=True)
z.to_csv(out/"full_endpoint.csv",index=False);e.to_csv(out/"early_endpoint.csv",index=False)
print("ENDPOINT_SUPPORT "+json.dumps(safe({"full":z.endpoint_status.value_counts().to_dict(),"early":e.endpoint_status.value_counts().to_dict(),"co_wet_quantiles":z.endpoint_co_wet.quantile([0,.25,.5,.75,1]).to_dict() if "endpoint_co_wet" in z else {}})),flush=True)
if "endpoint_co_wet" not in z or "endpoint_co_wet" not in e:raise SystemExit()
for g in [z,e]:g["low_precip"]=-np.log1p(g.bio12)
# Controls match endpoint availability and static sample access, not comparisons against graph geometry alone.
B=[k for k in C if k!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6","wet3","recurrence","continuity","sample_static_access","sample_snap_stable","sample_snap_dynamic","endpoint_observed_share"]
T=["endpoint_co_wet"];P=[("endpoint_co_wet","dry6")]
spec={"base":[],"endpoint":T,"moderation":T+["endpoint_co_wet*dry6"]};contrasts=[("endpoint","base"),("moderation","endpoint"),("moderation","base")]
evaluate(z,e,B,T,P,spec,contrasts,out,"Sampled dynamic (<90% long-term occurrence) wet endpoint with observed co-wet stable (>=90%) endpoint within 20 km along undirected RiverATLAS graph. Only known endpoint status; not all intervening reaches wet. >=2 snap each category, >=50% snap, >=12 known wet-dynamic events, >=50% event ascertainment. Controls static sampled reachability.")
