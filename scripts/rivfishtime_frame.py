"""RivFishTIME: freeze a geographically broad candidate donor/target frame.
Biological observations only: straight-line proximity is not water connectivity.
No fabricated absences at unobserved dates, no effect fitting.
"""
import argparse,csv,gzip,hashlib,io,json,math,re,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

PIN="0da01df14c38b250ca6a3d75cd2a089228c71e6f"
ROOT=f"https://raw.githubusercontent.com/genner-lab/freshwater_fish_climate/{PIN}/assets/"
FILES={"RivFishTIME_SurveyTable.csv.zip":(3831929,"a2b6176e93545965448278b65cfd9c5e4b7a656c"),
       "RivFishTIME_TimeseriesTable.csv":(1317534,"4fabd7af431ce8bcd93f76cf20efee2c4e5dc076")}
R=6371.0088
MIN_KM=.15
MAX_KM=25.
MAX_EDGES=2_000_000
META=("SourceID","SiteID","TimeSeriesID","Protocol","Latitude","Longitude","BioRealm","HydroBasin","Country","Waterbody")
def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def digest(b):return hashlib.sha256(b).hexdigest()
def acquire(out):
    out.mkdir(parents=True,exist_ok=True);receipt={}
    for name,(n,gitsha) in FILES.items():
        url=ROOT+name
        with requests.get(url,stream=True,timeout=(20,90)) as r:
            r.raise_for_status()
            data=bytearray()
            for chunk in r.iter_content(1024*1024):
                data.extend(chunk)
                if len(data)>n:raise ValueError("Pinned file larger than expected")
        b=bytes(data)
        if len(b)!=n or hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()!=gitsha:
            raise ValueError("Git blob identity mismatch")
        (out/name).write_bytes(b)
        receipt[name]={"url":url,"bytes":len(b),"git_blob_sha":gitsha,"sha256":digest(b)}
    return receipt

def readcsv(b):
    for encoding in ("utf-8-sig","cp1252","latin-1"):
        try:
            txt=b.decode(encoding,errors="strict");break
        except UnicodeDecodeError:continue
    # Do not silently normalize source field names, except BOM/whitespace.
    df=pd.read_csv(io.StringIO(txt),dtype=str,keep_default_na=False,low_memory=False)
    df.columns=[x.strip() for x in df.columns]
    return df,encoding

def norm(x):return re.sub(r"[^a-z0-9]","",str(x).lower())
def field(df,name,alts):
    hits=[c for c in df if norm(c) in {norm(name),*(norm(a) for a in alts)}]
    if len(hits)!=1:raise ValueError(f"Expected unique {name}: {hits}, schema {list(df.columns)}")
    return hits[0]

def canonical(x):return " ".join(str(x).strip().split())
def binomial(x):
    return bool(re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+",x)) and x.split()[1].lower() not in {"sp","spp","cf","aff","indet","unknown","unidentified"}
def valid(x):return bool(canonical(x)) and canonical(x).lower() not in {"na","nan","none","null","unknown","n/a"}

def geo(v):
    lat,lon=np.radians(v)
    return [math.cos(lat)*math.cos(lon),math.cos(lat)*math.sin(lon),math.sin(lat)]

def prepare(survey,meta):
    if not set(META)<=set(meta):raise ValueError("Time-series schema changed")
    sm={"TimeSeriesID":field(survey,"TimeSeriesID",[]),
        "SurveyID":field(survey,"SurveyID",["SamplingID","SampleID"]),
        "Year":field(survey,"Year",["SamplingYear"]),
        "Quarter":field(survey,"Quarter",["SamplingQuarter"]),
        "Species":field(survey,"Species",["ScientificName"]),
        "Abundance":field(survey,"Abundance",[]),
        "Unit":field(survey,"Unit",["UnitAbundance","AbundanceUnit","AbundanceUnits","Units"])}
    s=survey[list(sm.values())].rename(columns={v:k for k,v in sm.items()}).copy()
    for c in s:s[c]=s[c].map(canonical)
    m=meta[list(META)].copy()
    for c in m:m[c]=m[c].map(canonical)
    if m.TimeSeriesID.duplicated().any():raise ValueError("TimeSeriesID not unique")
    md={};m_ex=Counter()
    for z in m.to_dict("records"):
        if not all(valid(z[k]) for k in ("SourceID","SiteID","TimeSeriesID","Protocol","BioRealm","HydroBasin","Country")):
            m_ex["missing_group_metadata"]+=1;continue
        try:lat,lon=float(z["Latitude"]),float(z["Longitude"])
        except ValueError:m_ex["invalid_coordinates"]+=1;continue
        if not math.isfinite(lat) or not math.isfinite(lon) or not -90<=lat<=90 or not -180<=lon<=180:
            m_ex["invalid_coordinates"]+=1;continue
        z["Latitude"]=lat;z["Longitude"]=lon;md[z["TimeSeriesID"]]=z
    s["yn"]=pd.to_numeric(s.Year,errors="coerce");s["qn"]=pd.to_numeric(s.Quarter,errors="coerce")
    s["an"]=pd.to_numeric(s.Abundance,errors="coerce")
    ex=Counter();groups=defaultdict(list);allids=set(s.TimeSeriesID)
    for row in s.itertuples(index=False):
        if row.TimeSeriesID not in md:ex["no_valid_series_metadata_rows"]+=1;continue
        if not math.isfinite(row.yn) or row.yn!=int(row.yn) or not 1900<=row.yn<=2026 or not math.isfinite(row.qn) or row.qn not in (1,2,3,4):
            ex["unknown_or_invalid_quarter_year_rows"]+=1;continue
        if not valid(row.SurveyID):
            ex["missing_survey_id_rows"]+=1
            # Keep an invalid placeholder in the slot, not silently delete it.
        groups[(row.TimeSeriesID,int(row.yn),int(row.qn))].append((row.SurveyID,row.Species,row.an,row.Unit))
    events={};slot_ex=Counter()
    for key,items in groups.items():
        ids={r[0] for r in items};units={r[3] for r in items}
        if len(ids)!=1 or not all(valid(x) for x in ids):slot_ex["ambiguous_or_missing_survey_id"]+=1;continue
        if len(units)!=1 or not all(valid(x) for x in units):slot_ex["ambiguous_or_missing_unit"]+=1;continue
        if any(not math.isfinite(r[2]) or r[2]<0 for r in items):slot_ex["invalid_abundance"]+=1;continue
        if any(r[2]>0 and not binomial(r[1]) for r in items):slot_ex["unresolved_positive_taxon"]+=1;continue
        sp=frozenset(r[1] for r in items if r[2]>0)
        if not sp:slot_ex["no_positive_species"]+=1;continue
        events[key]={"survey":next(iter(ids)),"unit":next(iter(units)),"species":sp}
    receipt={"survey_schema":list(survey.columns),"resolved_fields":sm,"metadata_schema":list(meta.columns),
        "survey_rows":len(s),"metadata_rows":len(m),"raw_series_in_survey":len(allids),
        "raw_species_strings":int(s.Species.nunique()),"source_rows_excluded":dict(ex),"series_metadata_exclusions":dict(m_ex),
        "slots_examined":len(groups),"slots_excluded":dict(slot_ex),"eligible_survey_slots":len(events),
        "eligible_series":len({k[0] for k in events}),"eligible_species":len(set().union(*(v["species"] for v in events.values())) if events else set()),
        "year_range":[min(k[1] for k in events),max(k[1] for k in events)] if events else [],
        "survey_unit_slots":dict(Counter(v["unit"] for v in events.values()))}
    return md,events,receipt

def gkey(z):return (z["SourceID"],z["HydroBasin"],z["Protocol"])

def frame(md,events,out):
    series={k[0] for k in events};groups=defaultdict(list);slots=defaultdict(dict)
    for ts in series:groups[gkey(md[ts])].append(ts)
    for (ts,y,q),e in events.items():slots[ts][(y,q)]=e
    # Same series, exactly next year and same quarter, same abundance unit.
    repeat={}
    for ts in sorted(series):
        for (y,q),a in slots[ts].items():
            b=slots[ts].get((y+1,q))
            if b is not None and a["unit"]==b["unit"]:
                repeat[(ts,y,q)]=(a,b)
    stats=Counter();targets=defaultdict(set);counts=defaultdict(Counter)
    source_basin=set();basins=set();countries=set();realms=set();target_sites=set();species=set();source_ids=set();endpoints=set();static_edges=set()
    out.mkdir(parents=True,exist_ok=True)
    with gzip.open(out/"candidate_edges.csv.gz","wt",encoding="utf-8",newline="") as f:
        w=csv.writer(f);w.writerow(["source_series","target_series","year0","quarter","year1","distance_km",
            "source_id","hydrobasin","protocol","target_country","source_country","source_only_species_count"])
        for g,ids in sorted(groups.items()):
            ids=sorted(ids)
            if len(ids)<2:continue
            x=np.array([geo((md[i]["Latitude"],md[i]["Longitude"])) for i in ids])
            pairs=cKDTree(x).query_pairs(2*math.sin(MAX_KM/(2*R)),output_type="ndarray")
            for i,j in pairs:
                u,v=ids[int(i)],ids[int(j)]
                if md[u]["SiteID"]==md[v]["SiteID"]:continue
                dist=2*R*math.asin(min(1.,np.linalg.norm(x[i]-x[j])/2))
                if not MIN_KM<=dist<=MAX_KM:continue
                stats["static_proximity_pairs"]+=1
                for src,tgt in ((u,v),(v,u)):
                    for y,q in sorted(slots[src].keys()&slots[tgt].keys()):
                        k=(tgt,y,q);ab=repeat.get(k)
                        if ab is None:continue
                        a,b=ab;s=slots[src][(y,q)]
                        if s["unit"]!=a["unit"]:continue
                        stats["coobserved_directed_triplets"]+=1
                        if stats["coobserved_directed_triplets"]>MAX_EDGES:raise ValueError("Fixed candidate workload cap")
                        risk=s["species"]-a["species"]
                        # Keep zero-risk edges in the frame; no outcome-based
                        # selection of candidates. Species rows are unique per target.
                        w.writerow([src,tgt,y,q,y+1,f"{dist:.6f}",*g,md[tgt]["Country"],md[src]["Country"],len(risk)])
                        endpoints.update((src,tgt));static_edges.add(tuple(sorted((src,tgt))))
                        targets[k].update(risk)
                        counts[md[tgt]["BioRealm"]]["directed_triplets"]+=1
                        if risk:stats["nonempty_donor_inventory_triplets"]+=1
    for k,risk in targets.items():
        ts,y,q=k;z=md[ts];a,b=repeat[k];g=gkey(z)
        if not risk:continue
        got=risk&b["species"]
        counts[z["BioRealm"]].update({"unique_target_intervals":1,"candidate_species_intervals":len(risk),"later_detected":len(got)})
        stats["unique_target_intervals_with_donor_species"]+=1
        stats["candidate_species_intervals"]+=len(risk)
        stats["later_detected"]+=len(got)
        if z["Country"]!="USA":
            stats["non_USA_candidate_species_intervals"]+=len(risk)
            stats["non_USA_later_detected"]+=len(got)
        source_basin.add((g[0],g[1]));basins.add(g[1]);source_ids.add(g[0]);countries.add(z["Country"]);realms.add(z["BioRealm"]);target_sites.add(z["SiteID"]);species.update(risk)
    write(out/"candidate_endpoint_metadata.json",[md[k] for k in sorted(endpoints)])
    return {"candidate_endpoint_series":len(endpoints),"candidate_static_edges_with_observations":len(static_edges),
            "candidate_endpoint_metadata_sha256":digest((out/"candidate_endpoint_metadata.json").read_bytes()),
            "all_eligible_same_quarter_next_year_intervals":len(repeat),"all_repeat_series":len({k[0] for k in repeat}),
            "counts":dict(stats),"unique_target_intervals_with_any_coobserved_neighbor":len(targets),
            "support":{"target_sites":len(target_sites),"species":len(species),"source_datasets":len(source_ids),"basins":len(basins),
                       "source_basin_groups":len(source_basin),"countries":sorted(countries),"realms":sorted(realms)},
            "by_realm":dict(counts),"distance_range_km":[MIN_KM,MAX_KM],
            "candidate_frame_sha256":digest((out/"candidate_edges.csv.gz").read_bytes()),
            "scope":"co-observation and geographic proximity feasibility only; no verified water path, movement, true absence, or biological chronology effect"}

def tests():
    def m(ts,site,lon):return {"SourceID":"1","SiteID":site,"TimeSeriesID":ts,"Protocol":"Electrofishing",
        "Latitude":0.,"Longitude":lon,"BioRealm":"test","HydroBasin":"b","Country":"XXX","Waterbody":"r"}
    md={"a":m("a","A",0),"b":m("b","B",.02),"c":m("c","C",.04)}
    def e(sp):return {"survey":"id","unit":"count","species":frozenset(sp)}
    ev={("a",2000,2):e(["A aa"]),("a",2001,2):e(["A aa","B bb"]),
        ("b",2000,2):e(["B bb"]),("c",2000,2):e(["B bb"])}
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as d:
        z=frame(md,ev,Path(d))
        assert z["counts"]["coobserved_directed_triplets"]==2
        assert z["counts"]["candidate_species_intervals"]==1 and z["counts"]["later_detected"]==1
    # Actual observed source schema, including UnitAbundance.
    meta=pd.DataFrame([md["a"]])
    survey=pd.DataFrame([{"TimeSeriesID":"a","SurveyID":"x","Year":"2000","Quarter":"2",
                          "Species":"Abies test","Abundance":"1","UnitAbundance":"count"}])
    _,obs,receipt=prepare(survey,meta)
    assert len(obs)==1 and receipt["resolved_fields"]["Unit"]=="UnitAbundance"
    print("Observed-only triplet construction, target-species deduplication and actual unit schema tests passed",flush=True)

def run(out):
    out.mkdir(parents=True,exist_ok=True);data=out/"source"
    rc=acquire(data)
    with zipfile.ZipFile(data/"RivFishTIME_SurveyTable.csv.zip") as z:
        names=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name.lower()=="rivfishtime_surveytable.csv"]
        if len(names)!=1 or names[0].file_size>100*1024**2:raise ValueError("Unexpected survey archive layout")
        b=z.read(names[0])
    survey,enc=readcsv(b);meta,menc=readcsv((data/"RivFishTIME_TimeseriesTable.csv").read_bytes())
    print("RIVFISHTIME_SCHEMA "+json.dumps({"survey":list(survey.columns),"metadata":list(meta.columns),
        "survey_rows":len(survey),"metadata_rows":len(meta),"encodings":[enc,menc]}),flush=True)
    md,events,prep=prepare(survey,meta)
    result={"source_doi":"10.25829/idiv.1873-10-4000","data_paper_doi":"10.1111/geb.13210",
       "public_author_repository":"genner-lab/freshwater_fish_climate","pinned_commit":PIN,
       "source_files":rc,"survey_csv_sha256":digest(b),"encodings":{"survey":enc,"metadata":menc},
       "source_table_missing_from_mirror":True,"preparation":prep,"frame":frame(md,events,out)}
    write(out/"rivfishtime_frame_receipt.json",result)
    print("RIVFISHTIME_FRAME "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
