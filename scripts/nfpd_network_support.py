"""Conservative same-link gauge candidate audit (no flow series, no abundance effects)."""
import argparse,hashlib,json,zipfile,shutil,re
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
    q=pd.read_csv("support/qualified_survey_frame.csv")
    assert len(q)==92242
    c=pd.read_csv(next(Path("source/counts").glob("FW_*.zip")),usecols=["SURVEY_ID","SITE_ID","SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING","GEO_WATERBODY"],low_memory=False).drop_duplicates()
    keys=["SURVEY_ID","SITE_ID"]
    c=c[~c.duplicated(keys,keep=False)]
    # Preserve original frame membership; geometric failures cannot delete intervening years.
    q=q.merge(c,on=keys,how="left",validate="many_to_one")
    q=q.merge(gauges[["gauge_id","gauge_name","gauge_easting","gauge_northing"]],left_on="gauge",right_on="gauge_id",how="left",validate="many_to_one")
    # Single link within 50 m, for both survey and gauge. All link types
    # enter ambiguity detection; filtering only afterwards avoids forced snap.
    def snap(x,y):
        points=shapely.points(x,y);hit=tree.query(points,predicate="dwithin",distance=50)
        n=np.bincount(hit[0],minlength=len(points))
        idx=np.full(len(points),-1,dtype=int);good=n[hit[0]]==1;idx[hit[0,good]]=hit[1,good]
        return idx,n,points
    coords=["SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING","gauge_easting","gauge_northing"]
    for k in coords:q[k]=pd.to_numeric(q[k],errors="coerce")
    eligible=q[coords].notna().all(axis=1)&q.dist.le(2000)&q[coords].gt(0).all(axis=1)
    x=q.loc[eligible].copy()
    fi,fn,fp=snap(x[coords[0]].to_numpy(),x[coords[1]].to_numpy())
    gi,gn,gpt=snap(x[coords[2]].to_numpy(),x[coords[3]].to_numpy())
    same=(fi>=0)&(gi>=0)&(fi==gi)
    x["same_link"]=same;x["qual_link"]=False;x["upstream"]=False;x["catchment"]=False;x["river_name_corroboration"]=False;x["link_id"]=pd.NA
    for i in np.flatnonzero(same):
        idx=x.index[i];v=river.iloc[fi[i]];geom=shapes[fi[i]]
        form=norm(v.form);direction=norm(v.flow_direction)
        if form!="inlandriver" or norm(v.fictitious) not in ("false","0","no") or direction not in ("indirection","inoppositedirection"):continue
        x.loc[idx,"qual_link"]=True;x.loc[idx,"link_id"]=v.id
        fdist=geom.project(fp[i]);gdist=geom.project(gpt[i])
        # Upstream position and <=2km along-link separation.
        ds=gdist-fdist if direction=="indirection" else fdist-gdist
        x.loc[idx,"upstream"]=bool(0<=ds<=2000)
        pg=poly.loc[int(x.iloc[i].gauge_id)]
        x.loc[idx,"catchment"]=bool(pg.covers(fp[i]) and pg.distance(gpt[i])<=50)
        # Diagnostic textual corroboration, not a substitute for network.
        gname=norm(str(x.iloc[i].gauge_name).split(" at ",1)[0])
        names=[norm(v.watercourse_name),norm(v.watercourse_name_alternative)]
        x.loc[idx,"river_name_corroboration"]=bool(gname and any(a not in ("","nan","none") and (a==gname or a=="river"+gname or gname=="river"+a) for a in names))
    x["match"]=x.same_link&x.qual_link&x.upstream&x.catchment
    # This is a conservative geometry-supported candidate, not verified local discharge.
    cols=["same_link","qual_link","upstream","catchment","river_name_corroboration","match","link_id"]
    q=q.join(x[cols])
    q["match"]=q["match"].eq(True);q["river_name_corroboration"]=q.river_name_corroboration.eq(True)
    # Nullable string comparison returns missing rather than ambiguous object NA.
    # Combined with explicit match flags and fillna(False), unknown link IDs
    # can never certify an association.
    q["link_id"]=q.link_id.astype("string")
    q=q.sort_values(["LATIN_NAME","SITE_ID","year"])
    g=q.groupby(["LATIN_NAME","SITE_ID"],sort=False)
    tr=q.triple.eq(True)&q["match"]&g["match"].shift(1).eq(True)&g["match"].shift(2).eq(True)&q.gauge.eq(g.gauge.shift(1))&q.gauge.eq(g.gauge.shift(2))&q.link_id.eq(g.link_id.shift(1))&q.link_id.eq(g.link_id.shift(2))&q.year.eq(g.year.shift(1)+1)&q.year.eq(g.year.shift(2)+2)
    q["network_triple"]=tr.fillna(False)
    records=[]
    for sp,v in q.groupby("LATIN_NAME"):
        t=v[v.network_triple]
        records.append({"species":sp,"triple_rows":int(v.triple.sum()),"network_triplets":len(t),"sites":int(t.SITE_ID.nunique()),"years":int(t.year.nunique()),"gauges":int(t.gauge.nunique())})
    result={"frame_rows":len(q),"within_2km_candidates":len(x),"fish_single_link":int((fn==1).sum()),"gauge_single_link":int((gn==1).sum()),"same_link":int(same.sum()),"inland_direction_known_nonfictitious":int(x.qual_link.sum()),"geometry_supported_visits":int(x["match"].sum()),"name_corroboration_among_matches":int((x["match"]&x.river_name_corroboration).sum()),"form_values":{str(k):int(v) for k,v in river.form.value_counts(dropna=False).items()},"flow_direction_values":{str(k):int(v) for k,v in river.flow_direction.value_counts(dropna=False).items()},"fictitious_values":{str(k):int(v) for k,v in river.fictitious.value_counts(dropna=False).items()},"species":sorted(records,key=lambda v:-v["network_triplets"]),"scope":"Modern simplified network and gauge polygon geometry candidate; no actual flow, WFD historical reach identity or discharge transfer established."}
    q[["LATIN_NAME","SITE_ID","SURVEY_ID","year","gauge","dist","link_id","match","network_triple","river_name_corroboration"]].to_csv(out/"network_support_frame.csv",index=False)
    (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print("NFPD_NETWORK_SUPPORT "+json.dumps(result),flush=True)
if __name__=="__main__":main(Path("results"))
