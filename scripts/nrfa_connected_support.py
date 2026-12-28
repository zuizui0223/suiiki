"""NRFA inventory expansion: topology-only candidate and CAMELS polygon-verified subset."""
import argparse,hashlib,json,zipfile,shutil,re
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gp
import shapely
from shapely import STRtree
def verify(p,sha,n):
    assert p.stat().st_size==n
    with p.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==sha
def norm(v):return re.sub("[^a-z0-9]","",str(v).lower())
def main(out):
    out.mkdir(exist_ok=True)
    receipt=json.loads(Path("evidence/nfpd_network_source_20261226.json").read_text())["network_result"]
    p=Path("network/open_rivers.zip");verify(p,receipt["sha256_observed"],receipt["bytes"])
    with zipfile.ZipFile(p) as z:
        m=[i for i in z.infolist() if i.filename.endswith(".gpkg")];assert len(m)==1
        with z.open(m[0]) as a,Path("rivers.gpkg").open("wb") as b:shutil.copyfileobj(a,b)
    raw=json.loads(Path("evidence/nfpd_source_20261226.json").read_text())
    for job in raw["jobs"]:
        kind=job["receipt"]["kind"]
        if kind not in ("counts","camels"):continue
        for f in job["receipt"]["files"]:verify(Path("source")/kind/f["file"],f["sha256_observed"],f["bytes"])
    river=gp.read_file("rivers.gpkg",layer="watercourse_link")
    assert river.crs.to_epsg()==27700 and len(river)==193722 and river.id.is_unique
    assert river.geometry.notna().all() and river.geometry.is_valid.all()
    shapes=river.geometry.to_numpy();tree=STRtree(shapes)
    gauges=pd.read_csv("source/camels/camels_gb_v2_topographic_attributes.csv")
    bounds=gp.read_file("source/camels/camels_gb_v2_catchment_boundaries.shp")
    print("NFPD_BOUNDARY_SCHEMA "+json.dumps({"columns":list(bounds.columns),"crs":str(bounds.crs),"rows":len(bounds)}),flush=True)
    assert bounds.crs.to_epsg()==27700 and len(bounds)==671
    idfields=[k for k in bounds.columns if norm(k) in ("gaugeid","gauge","stationid","id")]
    assert len(idfields)==1,"unambiguous gauge polygon ID field"
    bounds["gid"]=pd.to_numeric(bounds[idfields[0]],errors="raise").astype(int)
    assert bounds.gid.is_unique and set(bounds.gid)==set(gauges.gauge_id)
    poly=bounds.set_index("gid").geometry
    rc=json.loads(Path("evidence/nrfa_station_source_20261227.json").read_text())["result"]
    p=Path("nrfa/station_info.json");verify(p,rc["sha256"],rc["bytes"])
    inventory=json.loads(p.read_text())["data"];assert len(inventory)==1604
    print("NRFA_SCHEMA "+json.dumps({"sample":inventory[0],"data_summary_keys":dict(Counter(k for s in inventory for k in (s.get("data-summary") or {})))}),flush=True)
    # Metadata only: no actual daily values inspected. Geographic reference
    # is cross-checked against published lat/long to avoid Irish grid confusion.
    from pyproj import Transformer
    tr=Transformer.from_crs(4326,27700,always_xy=True)
    rec=[]
    for s in inventory:
        gdlist=[v for v in (s.get("data-summary") or {}).get("data-types",[]) if v.get("data-type")=="gdf" and v.get("period")=="P1D" and v.get("units")=="m3/s"]
        if len(gdlist)!=1:continue
        gd=gdlist[0]
        grid=s.get("grid-reference") or {};ll=s.get("lat-long") or {}
        e=grid.get("easting");n=grid.get("northing")
        lon=ll.get("longitude");lat=ll.get("latitude")
        if not all(isinstance(k,(int,float)) and np.isfinite(k) for k in (e,n,lon,lat)):continue
        x,y=tr.transform(lon,lat)
        if e<=0 or n<=0 or np.hypot(e-x,n-y)>100:continue
        # Recognize explicit start/end metadata only; unknown format stays unknown.
        def dt(keys):
            for k in keys:
                if k in gd:
                    v=pd.to_datetime(gd[k],errors="coerce")
                    if pd.notna(v):return v
            return pd.NaT
        a=dt(["start-date","start","first-date","first"]);b=dt(["end-date","end","last-date","last"])
        rec.append({"gauge_id":s["id"],"gauge_name":s["name"],"gauge_easting":e,"gauge_northing":n,"start":a,"end":b,"camels_polygon":s["id"] in poly.index})
    ng=pd.DataFrame(rec)
    assert len(ng)>0 and ng.gauge_id.is_unique,"no unambiguously parsed daily-flow grid stations"
    print("NRFA_PARSE "+json.dumps({"coordinate_gdf_stations":len(ng),"dated":int((ng.start.notna()&ng.end.notna()).sum()),"gdf_sample":next((v for s in inventory for v in (s.get("data-summary") or {}).get("data-types",[]) if v.get("data-type")=="gdf"),{})},default=str),flush=True)
    # Freeze nearest NRFA eligible station before examining any fish outcomes.
    q=pd.read_csv("support/qualified_survey_frame.csv")
    assert len(q)==92242
    c=pd.read_csv(next(Path("source/counts").glob("FW_*.zip")),usecols=["SURVEY_ID","SITE_ID","SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING","GEO_WATERBODY"],low_memory=False).drop_duplicates()
    keys=["SURVEY_ID","SITE_ID"]
    c=c[~c.duplicated(keys,keep=False)]
    # Preserve original frame membership; geometric failures cannot delete intervening years.
    q=q.merge(c,on=keys,how="left",validate="many_to_one")
    from scipy.spatial import cKDTree
    q=q.rename(columns={"gauge":"camels_gauge","dist":"camels_dist"})
    q["gauge"]=np.nan;q["dist"]=np.nan
    xy=q[["SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING"]].apply(pd.to_numeric,errors="coerce").to_numpy()
    ix=np.flatnonzero(np.isfinite(xy).all(axis=1)&(xy>0).all(axis=1))
    # Exclude stations with explicit dates outside all study years; missing
    # dates remain topology-only and cannot pass the temporal gate.
    ng=ng[(ng.end.isna()|ng.end.ge(pd.Timestamp("2001-01-01")))&(ng.start.isna()|ng.start.le(pd.Timestamp("2022-12-31")))].sort_values("gauge_id").reset_index(drop=True)
    dd,ii=cKDTree(ng[["gauge_easting","gauge_northing"]].to_numpy()).query(xy[ix],k=2)
    unique=~np.isclose(dd[:,0],dd[:,1],rtol=0,atol=1e-6)
    ix=ix[unique];q.loc[q.index[ix],"gauge"]=ng.gauge_id.iloc[ii[unique,0]].to_numpy();q.loc[q.index[ix],"dist"]=dd[unique,0]
    q=q.merge(ng,left_on="gauge",right_on="gauge_id",how="left",validate="many_to_one")
    # Single link within 50 m, for both survey and gauge. All link types
    # enter ambiguity detection; filtering only afterwards avoids forced snap.
    def snap(x,y):
        points=shapely.points(x,y);hit=tree.query(points,predicate="dwithin",distance=50)
        n=np.bincount(hit[0],minlength=len(points))
        idx=np.full(len(points),-1,dtype=int);good=n[hit[0]]==1;idx[hit[0,good]]=hit[1,good]
        return idx,n,points
    coords=["SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING","gauge_easting","gauge_northing"]
    for k in coords:q[k]=pd.to_numeric(q[k],errors="coerce")
    # Verify geometric orientation independently against official hydro nodes.
    nodes=gp.read_file("rivers.gpkg",layer="hydro_node")
    assert nodes.crs.to_epsg()==27700 and len(nodes)==198460 and nodes.id.is_unique
    nodegeom=nodes.set_index("id").geometry
    start=river.start_node.map(nodegeom);end=river.end_node.map(nodegeom)
    geomstart=shapely.get_point(shapes,0);geomend=shapely.get_point(shapes,-1)
    direct=(shapely.distance(geomstart,start.to_numpy())<=1)&(shapely.distance(geomend,end.to_numpy())<=1)
    reverse=(shapely.distance(geomstart,end.to_numpy())<=1)&(shapely.distance(geomend,start.to_numpy())<=1)
    orient=direct^reverse
    direction=river.flow_direction.map(norm).to_numpy()
    official=(direction=="indirection")|(direction=="inoppositedirection")
    valid=orient&official&river.form.map(norm).eq("inlandriver").to_numpy()&river.fictitious.map(norm).isin(["false","0","no"]).to_numpy()
    sn=river.start_node.to_numpy();en=river.end_node.to_numpy()
    up=np.where(direction=="indirection",sn,en);dn=np.where(direction=="indirection",en,sn)
    # Direction relative to geometry coordinate ordering, not assumed from digitizing order.
    increasing=direct==(direction=="indirection")
    lengths=shapely.length(shapes)
    valid=valid&np.isfinite(lengths)&(lengths>0)
    incidence=Counter()
    for a,b in zip(sn,en):
        if pd.notna(a):incidence[a]+=1
        if pd.notna(b):incidence[b]+=1
    outgoing=defaultdict(list)
    for j in np.flatnonzero(valid):outgoing[up[j]].append(j)
    # A unique directed continuation is needed. All incident links count
    # at junctions, including non-inland/unknown edges: never call these junction-free.
    def position(i,p):
        d=shapes[i].project(p)
        return d if increasing[i] else lengths[i]-d
    def route(f,g,fp,gp):
        if f<0 or g<0 or not (valid[f] and valid[g]):return None
        a=position(f,fp);b=position(g,gp)
        if f==g:
            d=b-a
            return (d,0,[f]) if 0<=d<=5000 else None
        d=lengths[f]-a;seen={f};path=[f];junctions=0;i=f
        while d<=5000:
            node=dn[i];nxt=outgoing.get(node,[])
            if len(nxt)!=1:return None
            j=nxt[0]
            if j in seen:return None
            if incidence[node]!=2:junctions+=1
            path.append(j)
            if j==g:
                return (d+b,junctions,path) if d+b<=5000 else None
            d+=lengths[j];seen.add(j);i=j
        return None
    eligible=q[coords].notna().all(axis=1)&q.dist.le(5000)&q[coords].gt(0).all(axis=1)
    x=q.loc[eligible].copy()
    fi,fn,fp=snap(x[coords[0]].to_numpy(),x[coords[1]].to_numpy())
    gi,gn,gpt=snap(x[coords[2]].to_numpy(),x[coords[3]].to_numpy())
    result_rows=[];cache={}
    for i,idx in enumerate(x.index):
        # Cache identical observed geometry/gauge pair, NOT inferred nearest network reach.
        f,g=int(fi[i]),int(gi[i])
        gid=int(x.iloc[i].gauge_id)
        key=(f,g,fp[i].x,fp[i].y,gpt[i].x,gpt[i].y,gid)
        if key in cache:r=cache[key]
        else:
            r=route(f,g,fp[i],gpt[i])
            if r is not None:
                d,j,path=r
                polygon_ok=False
                if gid in poly.index:
                    pg=poly.loc[gid]
                    interior=[nodegeom.loc[dn[k]] for k in path[:-1]]
                    polygon_ok=bool(pg.covers(fp[i]) and pg.distance(gpt[i])<=50 and not any(pg.distance(p)>50 for p in interior))
                r=(float(d),int(j),len(path),"|".join(str(river.id.iloc[k]) for k in path),polygon_ok)
            cache[key]=r
        if r is not None:result_rows.append((idx,*r))
    cols=["path_m","junctions","links","path_id","polygon_ok"]
    mapped=pd.DataFrame(result_rows,columns=["idx"]+cols).set_index("idx")
    q=q.join(mapped);q["path_id"]=q.path_id.astype("string")
    q=q.sort_values(["LATIN_NAME","SITE_ID","year"]);g=q.groupby(["LATIN_NAME","SITE_ID"],sort=False)
    stable=q.triple.eq(True)&q.gauge.eq(g.gauge.shift(1))&q.gauge.eq(g.gauge.shift(2))&q.path_id.eq(g.path_id.shift(1))&q.path_id.eq(g.path_id.shift(2))&q.year.eq(g.year.shift(1)+1)&q.year.eq(g.year.shift(2)+2)
    policies={
        "same_link_2km":q.path_m.le(2000)&q.links.eq(1)&q.dist.le(2000),
        "junction_free_2km":q.path_m.le(2000)&q.junctions.eq(0)&q.dist.le(2000),
        "junction_free_5km":q.path_m.le(5000)&q.junctions.eq(0)&q.dist.le(5000),
        "connected_5km_diagnostic":q.path_m.le(5000)&q.dist.le(5000)
    }
    policies["polygon_verified_junction_free_2km"]=policies["junction_free_2km"]&q.polygon_ok.eq(True)
    policies["polygon_verified_junction_free_5km"]=policies["junction_free_5km"]&q.polygon_ok.eq(True)
    # Complete calendar year is a conservative metadata span check; actual
    # daily completeness and flags remain unverified.
    span=q.start.le(pd.to_datetime(q.year.astype(str)+"-01-01"))&q.end.ge(pd.to_datetime(q.year.astype(str)+"-12-31"))
    policies["dated_junction_free_2km"]=policies["junction_free_2km"]&span
    policies["dated_junction_free_5km"]=policies["junction_free_5km"]&span
    policies["dated_connected_5km_diagnostic"]=policies["connected_5km_diagnostic"]&span
    policies["dated_polygon_verified_junction_free_5km"]=policies["polygon_verified_junction_free_5km"]&span
    from nfpd_age_proxy import fold,SPECIES
    thresholds=json.loads(Path('size/thresholds.json').read_text())
    good={(r['species'],r['month']) for r in thresholds if r['status']=='QUALIFIED'}
    frozen_outcome=q.SITE_ID.map(fold).ge(6)&q.LATIN_NAME.isin(SPECIES)&pd.Series([(sp,m) in good for sp,m in zip(q.LATIN_NAME,q.month)],index=q.index)
    summaries={}
    for name,flag in policies.items():
        q[name]=flag
        g=q.groupby(["LATIN_NAME","SITE_ID"],sort=False)
        triple=(stable&flag&g[name].shift(1).eq(True)&g[name].shift(2).eq(True)).fillna(False)
        q[name+"_triple"]=triple
        t=q[triple]
        upper=t[frozen_outcome.loc[t.index]]
        species=[]
        for sp,v in t.groupby("LATIN_NAME"):
            species.append({"species":sp,"triplets":len(v),"sites":int(v.SITE_ID.nunique()),"years":int(v.year.nunique()),"gauges":int(v.gauge.nunique())})
        summaries[name]={"visits":int(flag.sum()),"triplets":len(t),"sites":int(t.SITE_ID.nunique()),"gauges":int(t.gauge.nunique()),"species":sorted(species,key=lambda v:-v["triplets"]),"meeting_floor":sum(v["triplets"]>=40 and v["sites"]>=6 and v["years"]>=10 for v in species),"frozen_size_outcome_upper_bound":len(upper),"size_upper_bound_by_species":{str(k):int(v) for k,v in upper.LATIN_NAME.value_counts().items()}}
    result={"nrfa_stations":len(inventory),"coordinate_gdf_stations":len(rec),"candidate_gauges":len(ng),"dated_gauges":int((ng.start.notna()&ng.end.notna()).sum()),"camels_polygon_gauges":int(ng.camels_polygon.sum()),"frame_rows":len(q),"within_5km":len(x),"fish_single_link":int((fn==1).sum()),"gauge_single_link":int((gn==1).sum()),"endpoint_geometry_direct":int(direct.sum()),"endpoint_geometry_reverse":int(reverse.sum()),"orientation_unambiguous":int(orient.sum()),"eligible_directed_inland_links":int(valid.sum()),"path_matches":len(mapped),"multi_link_matches":int(mapped.links.gt(1).sum()),"junction_crossing_matches":int(mapped.junctions.gt(0).sum()),"policies":summaries,"scope":"Nearest NRFA gauged daily flow station, current OS network, unique 50m snaps. Polygon checks only for CAMELS overlap; other matches topology-only. Metadata dates not actual daily completeness. Junction crossing diagnostic only; no local discharge inferred. Acknowledgement: Data from the UK National River Flow Archive."}
    q[["LATIN_NAME","SITE_ID","SURVEY_ID","year","gauge","dist"]+cols+list(policies)+[k+"_triple" for k in policies]].to_csv(out/"connected_frame.csv",index=False)
    (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NRFA_CONNECTED "+json.dumps(result),flush=True)
if __name__=="__main__":main(Path("results"))
