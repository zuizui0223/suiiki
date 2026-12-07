"""Observed detection resistance and incomplete recovery, same station-month support.
All-size catches, not replication of author juvenile model. Two sampling programs.
"""
import argparse,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
PINS={"DroughtCycleTimeSeries_1967thru2017_20180828.xlsx":{"id":24432287,"size":19784,"md5":"4c6dda8bb117cc0595905b14672e5bc6","sha256":"3d73041cb497d3dd3c28ebfec48f97f384cb1d77fa38a961b5ebd3233d5d02a7","url":"https://ndownloader.figshare.com/files/24432287"},"DJFMP Beach Seine Survey - EDI dataset.zip":{"id":24433778,"size":6673230,"md5":"aefbaa1edc4a48bb359b4c35fa1029bb","sha256":"0b1b3c9109cd846034929a105551c010b7a43ccf8f74b98831bbe598b6a55cc7","url":"https://ndownloader.figshare.com/files/24433778"},"FMWT 1967-2017 Dataset.zip":{"id":24435194,"size":24042929,"md5":"c5281d2365c85b4d1fd8ce95e0285477","sha256":"29fe7bb1729113ea3692d90d38d9e8ec58d87ad2df61c50dea9f6c57696839cb","url":"https://ndownloader.figshare.com/files/24435194"}}
PELG=("American Shad","Delta Smelt","Longfin Smelt","Splittail","Striped Bass","Threadfin Shad")
LITT=("Splittail","Mississippi Silverside","Largemouth Bass","Sacramento Sucker","Bluegill","Redear Sunfish","Chinook Salmon")
SCIENTIFIC={"American Shad":"alosa sapidissima","Delta Smelt":"hypomesus transpacificus","Longfin Smelt":"spirinchus thaleichthys",
    "Splittail":"pogonichthys macrolepidotus","Striped Bass":"morone saxatilis","Threadfin Shad":"dorosoma petenense",
    "Mississippi Silverside":"menidia audens","Largemouth Bass":"micropterus salmoides","Sacramento Sucker":"catostomus occidentalis",
    "Bluegill":"lepomis macrochirus","Redear Sunfish":"lepomis microlophus","Chinook Salmon":"oncorhynchus tshawytscha"}
CYCLES=(1,2,3,4,5)
SEASONS={"shared_fall":(9,10,11,12),"program_all_months":tuple(range(1,13))}
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=2,status_forcelist=[429,500,502,503,504],backoff_factor=.5,allowed_methods={"GET"})))
def require(b,msg):
    if not b:raise ValueError(msg)
def clean(x):
    return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def emit(tag,x):print(tag+" "+json.dumps(clean(x)),flush=True)
def obtain(raw):
    raw.mkdir(parents=True,exist_ok=True)
    for name,pin in PINS.items():
        p=raw/name
        if not p.exists():
            b=bytearray()
            with S.get(pin["url"],timeout=(15,90),stream=True) as r:
                emit("RECOVERY_DOWNLOAD",{"name":name,"status":r.status_code});r.raise_for_status()
                for c in r.iter_content(65536):
                    b.extend(c);require(len(b)<=pin["size"],"Byte cap")
            p.write_bytes(b)
        b=p.read_bytes()
        require(len(b)==pin["size"] and hashlib.md5(b).hexdigest()==pin["md5"] and hashlib.sha256(b).hexdigest()==pin["sha256"],"Pinned source changed")
def norm(s):
    return s.fillna("").astype(str).str.strip().str.lower().str.replace(r"\s+"," ",regex=True)
def tax(s):
    return norm(s).replace({"sacramento splittail":"splittail"})
def source_mapping(o,species):
    # Explicit common-name aliases and exact binomials. Source age-specific
    # striped bass codes are combined only when names specify that species
    # (or the exact scientific name), because this is all-size detection.
    common=tax(o.CommonName)
    scientific=norm(o.Genus)+" "+norm(o.Species)
    mapping={};labels={}
    for sp in species:
        mask=common.eq(sp.lower())|scientific.eq(SCIENTIFIC[sp])
        if sp=="Striped Bass":mask|=common.str.fullmatch(r"striped bass(?:[ -]+age[ -]*[0-3](?:\+)?|[ -]+adult|[ -]+juvenile|[ -]+yoy)")
        q=o.loc[mask,["OrganismCode","CommonName","Genus","Species"]].drop_duplicates()
        mapping[sp]=sorted(set(q.OrganismCode.dropna()))
        labels[sp]=json.loads(q.to_json(orient="records"))
    emit("RECOVERY_TAXON_MAPPING",labels)
    require(any(mapping.values()),"No focal taxon matches")
    return mapping,labels
def idnum(s):
    a=pd.to_numeric(s,errors="raise")
    require(a.notna().all() and (a%1==0).all(),"Noninteger ID")
    return a.astype("int64")
def zcsv(z,name,cols=None,encoding="utf-8-sig"):
    with z.open(name) as f:return pd.read_csv(f,usecols=cols,dtype=str,encoding=encoding,low_memory=False)
def dates(s):
    return pd.to_datetime(s,format="mixed",errors="coerce")
def phases(raw):
    d=pd.read_excel(raw/"DroughtCycleTimeSeries_1967thru2017_20180828.xlsx",sheet_name="Sheet2")
    require(d.Year.tolist()==list(range(1967,2018)),"Year identity")
    out={}
    for cycle in CYCLES:
        v={k.lower():d.loc[d[k]==cycle,"Year"].astype(int).tolist() for k in ("Pre","Drought","Recovery")}
        require(all(v.values()) and max(v["pre"])<min(v["drought"]) and max(v["drought"])<min(v["recovery"]),"Ordered phase definition")
        out[cycle]=v
    emit("RECOVERY_PHASES",out);return out
def fmwt(raw):
    with zipfile.ZipFile(raw/"FMWT 1967-2017 Dataset.zip") as z:
        root="FMWT_2020-05-06/"
        flag=["NetErrors","TowErrors","DataErrors","SampleErrors","OtherErrors"]
        f=zcsv(z,root+"Sample.csv",["SampleRowID","StationCode","MethodCode","DateID",*flag])
        date=zcsv(z,root+"Date.csv",["DateID","SampleDate"])
        c=zcsv(z,root+"Catch.csv",["CatchRowID","SampleRowID","OrganismCode","Catch"])
        o=zcsv(z,root+"OrganismsLookUp.csv",["OrganismCode","CommonName","Genus","Species"])
        idx=zcsv(z,"FMWT index stations_SS_BM.csv",["Station","Index"])
    for d,col in ((f,"SampleRowID"),(date,"DateID"),(c,"CatchRowID")):
        require(d[col].notna().all() and not d[col].duplicated().any(),"Duplicate/missing "+col)
    require(not idx.Station.dropna().duplicated().any(),"Duplicate index station")
    # Published index station list including regularly added stations.
    stations=set(idx.loc[idx.Index.isin(["1","1990","1991","2009","2010"]),"Station"].dropna())
    f=f.merge(date,on="DateID",how="left",validate="many_to_one")
    f["dt"]=dates(f.SampleDate);f["year"]=f.dt.dt.year;f["month"]=f.dt.dt.month
    base=f.MethodCode.eq("MWTR")&f.StationCode.isin(stations)&f.year.between(1967,2017)&f.month.isin([9,10,11,12])
    flags=f[flag].apply(lambda x:norm(x).isin(["0","0.0","false","no"])).all(axis=1)
    # Do not let missing or erroneous catch counts become target absences.
    o["tax"]=tax(o.CommonName)
    mapping,labels=source_mapping(o,PELG)
    resolved=tuple(sp for sp in PELG if mapping[sp])
    flat={code:sp for sp,cs in mapping.items() for code in cs}
    require(len(flat)==sum(map(len,mapping.values())),"Overlapping focal code")
    c["n"]=pd.to_numeric(c.Catch,errors="coerce")
    err_codes=set(o.loc[o.tax.str.contains(r"err code|missing ascii",regex=True),"OrganismCode"].dropna())
    bad=set(c.loc[c.n.isna()|(c.n<0)|c.OrganismCode.isin(err_codes),"SampleRowID"])
    valid=f[base&flags&~f.SampleRowID.isin(bad)].copy()
    p=c[c.SampleRowID.isin(valid.SampleRowID)&(c.n>0)&c.OrganismCode.isin(flat)].copy()
    p["species"]=p.OrganismCode.map(flat)
    d=valid[["SampleRowID","StationCode","year","month"]].rename(columns={"StationCode":"station"})
    for sp in resolved:d[sp]=d.SampleRowID.isin(set(p.loc[p.species==sp,"SampleRowID"])).astype("int8")
    # Sample.csv defines surveyed tows (including no catch rows); no
    # unsampled date/station rows are added.
    audit={"raw_samples":len(f),"selected_calendar_index_samples":int(base.sum()),"selected_quality_samples":len(d),
        "excluded_quality_flags":int((base&~flags).sum()),"excluded_bad_catch_samples":int((base&flags&f.SampleRowID.isin(bad)).sum()),
        "selected_stations":d.station.nunique(),"selected_years":sorted(map(int,d.year.unique())),
        "samples_without_catch_rows":int((~d.SampleRowID.isin(c.SampleRowID)).sum()),
        "focal_code_mapping":mapping,"taxon_labels":labels,"unresolved_focal_species":[sp for sp in PELG if not mapping[sp]],"flag_values":{k:sorted(f[k].fillna("[missing]").unique().tolist())[:20] for k in flag}}
    emit("RECOVERY_FMWT_FRAME",audit)
    return d.drop(columns="SampleRowID"),audit
def beach(raw):
    name="1976-2018_DJFMP_beach_seine_fish_and_water_quality_data.csv"
    use=["StationCode","SampleDate","SampleTime","MethodCode","GearConditionCode","OrganismCode","CommonName","Count"]
    with zipfile.ZipFile(raw/"DJFMP Beach Seine Survey - EDI dataset.zip") as z:
        station=zcsv(z,"DJFMP_Site_Check.csv",["StationCode","Region","Consistency_in_1995_2006","Consistency_in_2003_2011","Consistency_in_2011_2017"],encoding="cp1252")
        require(not station.StationCode.dropna().duplicated().any(),"Ambiguous beach station checklist")
        allowed=set(station.loc[station.Region.isin(["1","2","3","4","5"]),"StationCode"].dropna())
        taxonomy=zcsv(z,"DJFMP_Fish_Taxonomy.csv",["OrganismCode","CommonName","Genus","Species"])
        taxonomy["tax"]=tax(taxonomy.CommonName)
        mapping,labels=source_mapping(taxonomy,LITT)
        resolved=tuple(sp for sp in LITT if mapping[sp])
        flat={code:sp for sp,cs in mapping.items() for code in cs}
        require(len(flat)==sum(map(len,mapping.values())),"Overlapping focal code")
        events=set();detections={sp:set() for sp in resolved};bad=set();raw_rows=0;eligible_rows=0;invalid_rows=0
        with z.open(name) as stream:
            for chunk in pd.read_csv(stream,usecols=use,dtype=str,encoding="utf-8-sig",chunksize=125000):
                raw_rows+=len(chunk)
                dt=dates(chunk.SampleDate)
                ok=chunk.MethodCode.eq("SEIN")&chunk.GearConditionCode.eq("1")&chunk.StationCode.isin(allowed)&dt.dt.year.between(1995,2017)&chunk.SampleTime.notna()&chunk.SampleTime.str.strip().ne("")
                d=chunk[ok].copy();d["year"]=dt.loc[ok].dt.year.astype(int);d["month"]=dt.loc[ok].dt.month.astype(int)
                eligible_rows+=len(d)
                d["n"]=pd.to_numeric(d.Count,errors="coerce")
                keys=["StationCode","SampleDate","SampleTime","year","month"]
                # Distinguish observed event from absent date; exact site/date/time
                # is author grouping, no summation of repeat fish measurements.
                events.update(d.loc[d.n.notna()&(d.n>=0),keys].drop_duplicates().itertuples(index=False,name=None))
                invalid=d.n.isna()|(d.n<0)
                invalid_rows+=int(invalid.sum())
                bad.update(d.loc[invalid&d.OrganismCode.isin(flat),keys].drop_duplicates().itertuples(index=False,name=None))
                for sp in resolved:
                    codes=mapping[sp]
                    detections[sp].update(d.loc[d.OrganismCode.isin(codes)&(d.n>0),keys].drop_duplicates().itertuples(index=False,name=None))
    valid=sorted(events-bad)
    require(bool(valid),"No valid beach-seine events")
    d=pd.DataFrame(valid,columns=["station","date","time","year","month"])
    for sp in resolved:d[sp]=np.fromiter((k in detections[sp] for k in valid),dtype=np.int8,count=len(valid))
    audit={"raw_rows":raw_rows,"eligible_rows":eligible_rows,"invalid_count_rows":invalid_rows,
        "event_candidates":len(events),"invalid_focal_event_keys":len(bad),"valid_events":len(d),"selected_stations":d.station.nunique(),
        "selected_years":sorted(map(int,d.year.unique())),"focal_code_mapping":mapping,"taxon_labels":labels,
        "unresolved_focal_species":[sp for sp in LITT if not mapping[sp]],
        "scope":"SEIN, gear condition code 1, regions 1–5, 1995–2017; event = station/date/time; no imputed absent surveys."}
    emit("RECOVERY_BEACH_FRAME",audit);return d.drop(columns=["date","time"]),audit
def trajectory(p,d,r):
    if p==0:state="zero_baseline";rebound=None
    elif d>=p:state="no_drought_decline";rebound=None
    else:
        rebound=(r-d)/(p-d)
        if r>=p:state="restored"
        elif r>d:state="partial_rebound"
        else:state="no_rebound"
    return {"pre":p,"drought":d,"recovery":r,"resistance_ratio":d/p if p>0 else None,
        "recovery_to_baseline_ratio":r/p if p>0 else None,"recovered_fraction_of_loss":rebound,
        "drought_change_pp":100*(d-p),"recovery_change_pp":100*(r-d),"remaining_deficit_pp":100*(p-r),"state":state}
def analyze(d,program,species,ph):
    rows=[];support=[]
    for season,months in SEASONS.items():
        if program=="FMWT" and season=="program_all_months":continue
        q=d[d.month.isin(months)].copy()
        q["stratum"]=q.station.astype(str)+"|"+q.month.astype(str)
        g=q.groupby(["stratum","year"],sort=True)[list(species)].mean()
        n=q.groupby(["stratum","year"]).size()
        for cyc,phase in ph.items():
            if program=="DJFMP" and cyc<3:continue
            globally=set(q.year)
            py={k:[y for y in yy if y in globally] for k,yy in phase.items()}
            if not all(py.values()):
                support.append({"program":program,"season":season,"cycle":cyc,"status":"MISSING_PHASE_YEARS","phase_years":py});continue
            all_years=set(sum(py.values(),[]))
            g0=g[g.index.get_level_values("year").isin(all_years)]
            # No outcome-dependent support: fix station-months present in
            # every observed year. Sensitivity allows at least half the
            # observed years per phase, with equal station-month phase means.
            inventories={k:set(g0.index.get_level_values("stratum")[g0.index.get_level_values("year")==k]) for k in sorted(all_years)}
            for mode in ("all_years","half_each_phase"):
                if mode=="all_years":
                    common=set.intersection(*inventories.values())
                else:
                    common=set.union(*inventories.values())
                    common={u for u in common if all(sum(u in inventories[y] for y in yy)>=math.ceil(len(yy)/2) for yy in py.values())}
                z=g0.loc[g0.index.get_level_values("stratum").isin(common)]
                sup={"program":program,"season":season,"cycle":cyc,"mode":mode,"phase_years":py,
                    "missing_globally_scheduled_years":{k:sorted(set(phase[k])-set(v)) for k,v in py.items()},
                    "strata":len(common),"stations":len({u.split("|")[0] for u in common}),"station_month_years":len(z),
                    "events":int(n.reindex(z.index).sum()),"status":"OK" if len({u.split("|")[0] for u in common})>=5 else "INSUFFICIENT_STATIONS"}
                support.append(sup)
                if sup["status"]!="OK":continue
                vals={}
                for k,yy in py.items():
                    a=z.loc[z.index.get_level_values("year").isin(yy)].groupby(level="stratum").mean()
                    require(len(a)==len(common),"Common phase support")
                    vals[k]=a.mean()
                for sp in species:
                    r=trajectory(float(vals["pre"][sp]),float(vals["drought"][sp]),float(vals["recovery"][sp]))
                    rows.append({"program":program,"season":season,"mode":mode,"cycle":cyc,"species":sp,**r})
    return rows,support
def main(raw,out):
    out.mkdir(parents=True,exist_ok=True);obtain(raw);ph=phases(raw)
    results=[];support=[];frames={}
    for program,loader,species in (("FMWT",fmwt,PELG),("DJFMP",beach,LITT)):
        d,a=loader(raw);frames[program]=a
        available=tuple(sp for sp in species if sp in d.columns)
        require(bool(available),"No identified focal taxa")
        r,s=analyze(d,program,available,ph);results.extend(r);support.extend(s)
        pd.DataFrame(results).to_csv(out/"species_cycle_recovery.csv",index=False)
        write(out/"support.json",support);write(out/"frame_receipt.json",frames)
    # Both programs have three shared late cycles; report all five FMWT
    # cycles separately. No pooling of gear-specific detection probabilities.
    summaries=[]
    for program in ("FMWT","DJFMP"):
        for season,mode in (("shared_fall","all_years"),("shared_fall","half_each_phase"),("program_all_months","all_years"),("program_all_months","half_each_phase")):
            q=[r for r in results if r["program"]==program and r["season"]==season and r["mode"]==mode and r["cycle"]>=3]
            if not q:continue
            decline=[r for r in q if r["state"] in ("restored","partial_rebound","no_rebound")]
            summaries.append({"program":program,"season":season,"mode":mode,"species_cycle_rows":len(q),"states":dict(pd.Series([r["state"] for r in q]).value_counts()),
                "declined_rows":len(decline),"rebounded_rows":sum(r["state"] in ("restored","partial_rebound") for r in decline),
                "restored_rows":sum(r["state"]=="restored" for r in decline),
                "median_resistance_ratio":float(np.median([r["resistance_ratio"] for r in q if r["resistance_ratio"] is not None])) if any(r["resistance_ratio"] is not None for r in q) else None,
                "median_recovery_to_baseline":float(np.median([r["recovery_to_baseline_ratio"] for r in q if r["recovery_to_baseline_ratio"] is not None])) if any(r["recovery_to_baseline_ratio"] is not None for r in q) else None})
    res={"scope":"All-size observed detection frequencies; same station-month support within each event and program; exploratory descriptive, not detection-corrected occupancy or population abundance. Shared fall months and cycles 3–5 for descriptive program comparison. Published drought phases differ in duration; one system, programs confounded with gear and habitat; no p-values.",
        "frames":frames,"support":support,"summaries":summaries,"results":results}
    write(out/"recovery_summary.json",res)
    emit("RECOVERY_SUPPORT",support);emit("RECOVERY_SUMMARY",summaries)
    emit("RECOVERY_PRIMARY",[r for r in results if r["season"]=="shared_fall" and r["mode"]=="all_years"])
def tests():
    assert trajectory(.5,.2,.4)["state"]=="partial_rebound"
    assert trajectory(.5,.2,.5)["state"]=="restored"
    assert trajectory(.5,.2,.1)["state"]=="no_rebound"
    assert trajectory(0,.2,.1)["resistance_ratio"] is None
    assert math.isclose(trajectory(.5,.25,.375)["recovered_fraction_of_loss"],.5)
    print("Recovery trajectory algebra tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--raw",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:main(a.raw,a.out)
