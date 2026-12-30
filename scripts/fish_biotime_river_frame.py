"""BioTIME river candidate reconstruction, source/geographic overlap and network linkage.
No biological inference from unqualified sampling protocols; candidate outcomes only.
"""
import json,re,hashlib,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,pandas as pd,geopandas as gpd,shapely
from scipy.spatial import cKDTree
from shapely.affinity import scale
from rivfishtime_frame import acquire,readcsv
o=Path("bio_frame");o.mkdir(exist_ok=True)
def dump(name,x):
    (o/name).write_text(json.dumps(x,indent=2,default=str,allow_nan=False))
def xyz(lon,lat):
    a,b=np.deg2rad(lon),np.deg2rad(lat)
    return np.column_stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
def main():
    m=pd.read_csv("bio/candidate_studies.csv",dtype={"STUDY_ID":str})
    assert m.STUDY_ID.is_unique and len(m)==64
    # Explicit lotic habitat only; mixed lake/river, wetlands and vague freshwater held separately.
    habitat=m.HABITAT.fillna("").str.lower()
    lotic=habitat.str.contains(r"\b(?:river|rivers|stream|streams|creek|creeks|headwater|pool / riffle|pool riffle)\b",regex=True)
    mixed=habitat.str.contains(r"\b(?:lake|lakes|reservoir|wetland|wetlands|man-made)\b",regex=True)
    m["habitat_gate"]=np.select([lotic&~mixed,lotic&mixed],["LOTIC_CANDIDATE","MIXED_REVIEW"],default="OTHER_OR_UNSPECIFIED")
    m[["STUDY_ID","HABITAT","TITLE","METHODS","SUMMARY_METHODS","DATA_SOURCE","WEB_LINK","START_YEAR","END_YEAR","habitat_gate"]].to_csv(o/"study_review.csv",index=False)
    a=pd.read_csv("bio/candidate_observations.csv",dtype={"STUDY_ID":str,"SAMPLE_DESC":str},low_memory=False)
    assert len(a)==778404 and {"LATITUDE","LONGITUDE","YEAR","MONTH","DAY","VALID_NAME","ABUNDANCE","SAMPLE_DESC","STUDY_ID"}<=set(a)
    ledger={"source_rows":len(a),"habitat_studies":m.habitat_gate.value_counts().to_dict(),"stages":{}}
    a=a[a.STUDY_ID.isin(m.loc[m.habitat_gate.eq("LOTIC_CANDIDATE"),"STUDY_ID"])].copy()
    ledger["stages"]["lotic_rows"]=len(a)
    for k in ["LATITUDE","LONGITUDE","YEAR","MONTH","DAY","ABUNDANCE"]:a[k]=pd.to_numeric(a[k],errors="coerce")
    a=a[a.LATITUDE.between(-85,85)&a.LONGITUDE.between(-179.95,179.95)&a.YEAR.between(1985,2021)&a.YEAR.mod(1).eq(0)&a.MONTH.between(1,12)&a.MONTH.mod(1).eq(0)&a.DAY.between(1,31)&a.DAY.mod(1).eq(0)].copy()
    dates=pd.to_datetime(a[["YEAR","MONTH","DAY"]].rename(columns=str.lower),errors="coerce")
    a=a[dates.notna()].copy();a["date"]=dates[dates.notna()]
    a["species"]=a.VALID_NAME.fillna("").str.strip()
    a["taxon_ok"]=a.species.str.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+")&~a.species.str.contains(r"\b(?:sp|spp|cf|aff|indet|unknown|unidentified)\b",case=False)
    a["row_ok"]=np.isfinite(a.ABUNDANCE)&a.ABUNDANCE.ge(0)&(~a.ABUNDANCE.gt(0)|a.taxon_ok)&a.SAMPLE_DESC.notna()&a.SAMPLE_DESC.str.strip().ne("")
    ledger["stages"]["dated_located_rows"]=len(a)
    keys=["STUDY_ID","LATITUDE","LONGITUDE","YEAR","MONTH"]
    events={};drops=Counter();sample_counts=Counter()
    for key,g in a.groupby(keys,sort=True):
        # Exact sample descriptor and date; do not merge visits or count absence from missing events.
        if g.date.nunique()!=1 or g.SAMPLE_DESC.nunique(dropna=False)!=1:drops["multiple_or_ambiguous_visits"]+=1;continue
        if not g.row_ok.all():drops["invalid_abundance_taxon_or_sample"]+=1;continue
        sp=frozenset(g.loc[g.ABUNDANCE.gt(0),"species"])
        if not sp:drops["no_detected_species"]+=1;continue
        events[key]=sp;sample_counts[key[0]]+=1
    ledger["event_exclusions"]=dict(drops);ledger["events"]=len(events);ledger["events_by_study"]=dict(sample_counts)
    rows=[];sites=[]
    for (study,lat,lon,y,month),b in events.items():
        a0=events.get((study,lat,lon,y-1,month))
        if a0 is None:continue
        sid=hashlib.sha256(f"{study}|{lat:.17g}|{lon:.17g}".encode()).hexdigest()[:24]
        earlier=set().union(*(events.get((study,lat,lon,y-i,month),frozenset()) for i in range(2,6)))
        risk=earlier-a0
        rows.append(dict(series=sid,study=study,lat=lat,lon=lon,year=int(y),month=int(month),n0=len(a0),n1=len(b),jaccard=len(a0^b)/len(a0|b),gains=len(b-a0),losses=len(a0-b),reappearance_risk=len(risk),reappearance_detected=len(risk&b)))
    p=pd.DataFrame(rows,columns=["series","study","lat","lon","year","month","n0","n1","jaccard","gains","losses","reappearance_risk","reappearance_detected"])
    p.to_csv(o/"candidate_pairs.csv",index=False)
    pts=p[["series","study","lat","lon"]].drop_duplicates().reset_index(drop=True)
    assert pts.series.is_unique
    ledger.update(pairs=len(p),sites=len(pts),studies=int(pts.study.nunique()))
    print("BIO_FRAME "+json.dumps(ledger,default=str),flush=True)
    dump("frame.json",ledger)
    if pts.empty:raise RuntimeError("No eligible repeated locations; inspect gates")
    # All RivFishTIME coordinates, not only the previously fitted subset.
    receipt=acquire(o/"rivt_source")
    old,_=readcsv((o/"rivt_source/RivFishTIME_TimeseriesTable.csv").read_bytes())
    old["lat"]=pd.to_numeric(old.Latitude,errors="coerce");old["lon"]=pd.to_numeric(old.Longitude,errors="coerce")
    old=old[old.lat.between(-90,90)&old.lon.between(-180,180)].copy()
    d,j=cKDTree(xyz(old.lon,old.lat)).query(xyz(pts.lon,pts.lat));pts["nearest_rivt_km"]=2*6371.0088*np.arcsin(np.minimum(1,d/2))
    pts["nearest_rivt_source"]=old.iloc[j].SourceID.to_numpy()
    pts["near_rivt_10km"]=pts.nearest_rivt_km.le(10)
    f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
    with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
    with zipfile.ZipFile(f) as z:z.extractall("original")
    b=gpd.read_file("original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"})
    assert len(b)==3119 and b.basin.is_unique and b.crs.to_epsg()==4326
    b=b[b.is_valid&~b.is_empty&((b.bounds.maxx-b.bounds.minx)<180)][["basin","geometry"]]
    def basin_map(a,id):
        g=gpd.GeoDataFrame(a[[id,"lon","lat"]],geometry=gpd.points_from_xy(a.lon,a.lat),crs=4326)
        j=gpd.sjoin(g,b,how="left",predicate="within")[[id,"basin"]]
        n=j.groupby(id).basin.count()
        return j[j[id].map(n).eq(1)].dropna().drop_duplicates(id)
    old["old_row"]=np.arange(len(old))
    old_b=set(basin_map(old,"old_row").basin)
    pts=pts.merge(basin_map(pts,"series"),how="left",on="series",validate="one_to_one")
    prev=pd.read_csv("prior/mapped_pairs.csv",usecols=["basin"])
    panel=pd.read_csv("prior/richness_panel.csv")
    pts["basin_in_any_rivt"]=pts.basin.isin(old_b)
    pts["basin_in_prior_dynamics"]=pts.basin.isin(prev.basin)
    pts["basin_in_richness_panel"]=pts.basin.isin(panel.basin)
    by=pts.groupby("study").agg(sites=("series","size"),near_rivt=("near_rivt_10km","sum"),in_any_rivt_basin=("basin_in_any_rivt","sum"))
    # Study-level geographic flags, NOT source independence. Protocol review remains mandatory.
    pts["study_any_near_rivt"]=pts.study.map(by.near_rivt).gt(0)
    pts["geo_unused_candidate"]=pts.basin.notna()&~pts.basin_in_any_rivt&~pts.study_any_near_rivt
    pts.to_csv(o/"station_basin_candidates.csv",index=False)
    by.to_csv(o/"study_overlap.csv")
    ledger["geography"]={"matched_basin":int(pts.basin.notna().sum()),"within_10km_rivt":int(pts.near_rivt_10km.sum()),"unused_candidate_sites":int(pts.geo_unused_candidate.sum()),"unused_candidate_basins":int(pts.loc[pts.geo_unused_candidate,"basin"].nunique()),"unused_candidate_studies":int(pts.loc[pts.geo_unused_candidate,"study"].nunique()),"prior_panel_sites":int(pts.basin_in_richness_panel.sum()),"old_source":receipt}
    dump("frame.json",ledger)
    print("BIO_GEO "+json.dumps(ledger["geography"],default=str),flush=True)
if __name__=="__main__":main()
