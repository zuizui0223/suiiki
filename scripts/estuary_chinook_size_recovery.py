"""Chinook size-structured seasonal detection recovery on frozen DJFMP sites.
No genotype, cohort, age, hatchery origin, individual movement or survival inference.
"""
import argparse,json,math,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import estuary_drought_recovery as src

BLOCKS={"Jan-Apr":(1,2,3,4),"May-Aug":(5,6,7,8),"Sep-Dec":(9,10,11,12)}
CUTS=(70,100)
CATEGORIES=("small_only","large_only","mixed","unknown")
KEYS=["StationCode","SampleDate","SampleTime","year","month"]
def require(b,msg):
    if not b:raise ValueError(msg)
def category(mask):
    # Any positive record with missing/invalid length keeps the event
    # unknown, even if other positive records have a measured length.
    if mask&4:return "unknown"
    return {0:"not_detected",1:"small_only",2:"large_only",3:"mixed"}[mask]
def bitmask(fl,cut):
    a=np.asarray(fl,float)
    valid=np.isfinite(a)&(a>0)
    return np.where(~valid,4,np.where(a<cut,1,2)).astype(np.uint8)
def frame(raw,expected):
    filename="1976-2018_DJFMP_beach_seine_fish_and_water_quality_data.csv"
    use=["StationCode","SampleDate","SampleTime","MethodCode","GearConditionCode","OrganismCode","CommonName","Count","FL","StageCode","MarkCode","RaceByLength"]
    events=set();bad=set();chinook=set()
    masks={cut:defaultdict(int) for cut in CUTS}
    audit=Counter();lengths=Counter();race=Counter();stage=Counter();mark=Counter();year_audit=defaultdict(Counter)
    focal={v for a in expected["focal_code_mapping"].values() for v in a}
    require(expected["focal_code_mapping"]["Chinook Salmon"]==["CHN"],"Frozen species code")
    with zipfile.ZipFile(raw/"DJFMP Beach Seine Survey - EDI dataset.zip") as z:
        stations=src.zcsv(z,"DJFMP_Site_Check.csv",["StationCode","Region"],encoding="cp1252")
        require(not stations.StationCode.dropna().duplicated().any(),"Ambiguous station identity")
        allowed=set(stations.loc[stations.Region.isin(["1","2","3","4","5"]),"StationCode"].dropna())
        with z.open(filename) as f:
            for ch in pd.read_csv(f,usecols=use,dtype=str,encoding="utf-8-sig",chunksize=125000):
                audit["raw_rows"]+=len(ch)
                dt=src.dates(ch.SampleDate)
                ok=ch.MethodCode.eq("SEIN")&ch.GearConditionCode.eq("1")&ch.StationCode.isin(allowed)&dt.dt.year.between(1995,2017)&ch.SampleTime.notna()&ch.SampleTime.str.strip().ne("")
                d=ch[ok].copy();d["year"]=dt.loc[ok].dt.year.astype(int);d["month"]=dt.loc[ok].dt.month.astype(int)
                audit["eligible_rows"]+=len(d);d["n"]=pd.to_numeric(d.Count,errors="coerce")
                invalid=d.n.isna()|(d.n<0)
                audit["invalid_count_rows"]+=int(invalid.sum())
                events.update(d.loc[~invalid,KEYS].drop_duplicates().itertuples(index=False,name=None))
                bad.update(d.loc[invalid&d.OrganismCode.isin(focal),KEYS].drop_duplicates().itertuples(index=False,name=None))
                c=d[d.OrganismCode.eq("CHN")&(d.n>0)].copy()
                audit["chinook_positive_count_rows"]+=len(c)
                c["fl"]=pd.to_numeric(c.FL,errors="coerce")
                missing=~np.isfinite(c.fl)|(c.fl<=0)
                audit["chinook_invalid_or_nonpositive_fl_rows"]+=int(missing.sum())
                audit["chinook_positive_fl_gt_200_rows"]+=int((c.fl>200).sum())
                audit["chinook_positive_fl_gt_300_rows"]+=int((c.fl>300).sum())
                lengths.update(c.loc[~missing,"fl"].astype(float))
                for col,ct in (("RaceByLength",race),("StageCode",stage),("MarkCode",mark)):
                    ct.update(c[col].fillna("[missing]").astype(str))
                for y,g in c.groupby("year"):
                    year_audit[int(y)]["positive_rows"]+=len(g)
                    year_audit[int(y)]["unknown_size_rows"]+=int((~np.isfinite(g.fl)|(g.fl<=0)).sum())
                chinook.update(c[KEYS].drop_duplicates().itertuples(index=False,name=None))
                for cut in CUTS:
                    # OR within each raw-positive event and across chunks.
                    c["bit"]=bitmask(c.fl.to_numpy(float),cut)
                    for key,v in c.groupby(KEYS,sort=False).bit.agg(lambda a:int(np.bitwise_or.reduce(a.to_numpy(np.uint8)))).items():
                        masks[cut][key]|=int(v)
    valid=sorted(events-bad)
    frame_audit={"raw_rows":audit["raw_rows"],"eligible_rows":audit["eligible_rows"],"invalid_count_rows":audit["invalid_count_rows"],
        "event_candidates":len(events),"invalid_focal_event_keys":len(bad),"valid_events":len(valid),
        "selected_stations":len({k[0] for k in valid}),"selected_years":sorted({k[3] for k in valid})}
    require(all(expected[k]==v for k,v in frame_audit.items()),"Frozen event frame mismatch")
    d=pd.DataFrame(valid,columns=["station","date","time","year","month"])
    d["all_size"]=[int(k in chinook) for k in valid]
    for cut in CUTS:
        cc=np.array([category(masks[cut].get(k,0)) for k in valid])
        require(np.array_equal(cc!="not_detected",d.all_size.to_numpy(bool)),"Size partition does not reproduce positive events")
        for k in CATEGORIES:d[f"{cut}_{k}"]=(cc==k).astype("int8")
        require(np.array_equal(d[[f"{cut}_{k}" for k in CATEGORIES]].sum(axis=1),d.all_size),"Additive event partition")
    rec={"frame":frame_audit,"positive_events":int(d.all_size.sum()),"size_rows":dict(audit),
         "positive_fl_range":[min(lengths),max(lengths)] if lengths else None,
         "largest_recorded_fl":[[float(k),v] for k,v in sorted(lengths.items(),reverse=True)[:15]],
         "race_by_length_row_labels":dict(race),"stage_row_labels":dict(stage),"mark_row_labels":dict(mark),
         "year_length_audit":{str(y):dict(v) for y,v in sorted(year_audit.items())},
         "event_size_counts":{str(c):{k:int(d[f"{c}_{k}"].sum()) for k in CATEGORIES} for c in CUTS},
         "scope":"Positive-record row labels are not numbers of fish; no age, race, hatchery, or life-stage assignment. All finite positive FL values preserved, extreme values audited."}
    src.emit("CHINOOK_SIZE_FRAME",rec)
    return d,rec
def weighted_phase(q,yy,cols):
    z=q[q.index.get_level_values("year").isin(yy)]
    # equal years per station-month, equal months per station,
    # equal stations, precisely as frozen seasonal diagnostic.
    return z[cols].groupby(level=["station","month"]).mean().groupby(level="station").mean().mean()
def compute(d,prior):
    cols=["all_size",*[f"{c}_{k}" for c in CUTS for k in CATEGORIES]]
    g=d.groupby(["station","month","year"],sort=True)[cols].mean()
    results=[];seasonal=[]
    prior_rows={(r["cycle"],r["minimum_months_per_block"]):r for r in prior["paired"] if r["species"]=="Chinook Salmon"}
    for sup in prior["support"]:
        if sup["status"]!="OK":continue
        cyc=sup["cycle"];minimum=sup["minimum_months_per_block"];phase=sup["phase_years"];years=set(sum(phase.values(),[]))
        q=g[g.index.get_level_values("year").isin(years)]
        complete=q.groupby(level=["station","month"]).size();complete=complete[complete==len(years)]
        by={str(s):set(int(m) for m in a.index.get_level_values("month")) for s,a in complete.groupby(level="station")}
        sites=sorted(s for s,mm in by.items() if all(len(mm&set(m))>=minimum for m in BLOCKS.values()))
        require(sites==sup["site_ids"],"Frozen site identity")
        require({k:sum(len(by[s]&set(m)) for s in sites) for k,m in BLOCKS.items()}==sup["months_per_block"],"Frozen month counts")
        old=prior_rows[(cyc,minimum)];block_records={}
        for name,months in BLOCKS.items():
            mm={(s,m) for s in sites for m in by[s]&set(months)}
            z=q.loc[[(str(s),int(m)) in mm for s,m,y in q.index]]
            require(len(z)==len(mm)*len(years),"Missing complete stratum")
            vals={k:weighted_phase(z,yy,cols) for k,yy in phase.items()}
            total=src.trajectory(*[float(vals[k]["all_size"]) for k in ("pre","drought","recovery")])
            require(abs(total["drought_change_pp"]-old["drought_change_pp"][name])<1e-9 and abs(total["recovery_change_pp"]-old["recovery_change_pp"][name])<1e-9,"Archived all-size seasonal contrast mismatch")
            require(total["state"]==old["states"][name],"Archived recovery state mismatch")
            block_records[name]={"all_size":total,"cutoffs":{}}
            for cut in CUTS:
                part={k:src.trajectory(*[float(vals[p][f"{cut}_{k}"]) for p in ("pre","drought","recovery")]) for k in CATEGORIES}
                for key in ("pre","drought","recovery","drought_change_pp","recovery_change_pp"):
                    require(abs(sum(x[key] for x in part.values())-total[key])<1e-9,"Additive phase or change mismatch")
                share={p:{k:part[k][p]/total[p] if total[p]>0 else None for k in CATEGORIES} for p in ("pre","drought","recovery")}
                block_records[name]["cutoffs"][str(cut)]={"classes":part,"conditional_event_shares":share}
                results.append({"cycle":cyc,"minimum_months_per_block":minimum,"stations":len(sites),"block":name,"cutoff":cut,"all_size":total,"classes":part,"conditional_event_shares":share})
        # This is a three-block equal-weight detection index, NOT annual
        # population abundance or monthly phenology inferred at missing sites.
        annual={p:float(np.mean([block_records[n]["all_size"][p] for n in BLOCKS])) for p in ("pre","drought","recovery")}
        for cut in CUTS:
            ct=str(cut)
            rec={n:{k:v["recovery_change_pp"] for k,v in b["cutoffs"][ct]["classes"].items()} for n,b in block_records.items()}
            total_rec={n:b["all_size"]["recovery_change_pp"] for n,b in block_records.items()}
            contrast=lambda q:(q["Jan-Apr"]+q["May-Aug"])/2-q["Sep-Dec"]
            total_contrast=contrast(total_rec)
            components={k:contrast({n:rec[n][k] for n in BLOCKS}) for k in CATEGORIES}
            require(abs(sum(components.values())-total_contrast)<1e-9,"Contrast decomposition")
            seasonal.append({"cycle":cyc,"minimum_months_per_block":minimum,"cutoff":cut,
                "equal_block_detection_index":src.trajectory(annual["pre"],annual["drought"],annual["recovery"]),
                "all_size_recovery_pp":total_rec,"class_recovery_pp":rec,"spring_summer_vs_fall_contrast_pp":total_contrast,
                "contrast_components_pp":components,"small_only_fraction_of_contrast":components["small_only"]/total_contrast if total_contrast else None,
                "unknown_fraction_of_contrast":components["unknown"]/total_contrast if total_contrast else None})
    require(len(results)==24 and len(seasonal)==8,"Frozen evaluated seasonal panels")
    return results,seasonal
def run(raw,out,prior,baseline):
    out.mkdir(parents=True,exist_ok=True)
    p=json.loads(prior.read_text());b=json.loads(baseline.read_text())
    require(p["run_id"]==47738336597 and b["run_id"]==47737123178,"Archived run identity")
    src.PINS={k:v for k,v in src.PINS.items() if k.startswith("DJFMP")}
    src.obtain(raw)
    d,receipt=frame(raw,b["frames"]["DJFMP"])
    src.write(out/"frame_receipt.json",receipt)
    result,contrasts=compute(d,p)
    summary={"scope":"Post-result selected Chinook diagnostic, same data and exact frozen site/month weighting, no independent replication. Length cutoffs 70/100 in recorded FL units, not measured maturity or genetic stock. Mutually exclusive positive event classes; no counts treated as abundance. Equal-block detection index is not annual population size. No p-values or movement inference.",
        "frame":receipt,"results":result,"contrast_decomposition":contrasts}
    src.write(out/"chinook_size_recovery.json",summary)
    flat=[]
    for r in result:
        for k,v in r["classes"].items():flat.append({a:r[a] for a in ("cycle","minimum_months_per_block","stations","block","cutoff")} | {"class":k} | v)
    pd.DataFrame(flat).to_csv(out/"chinook_size_phase_classes.csv",index=False)
    src.emit("CHINOOK_SIZE_CONTRASTS",contrasts)
    src.emit("CHINOOK_SIZE_PHASES",result)
def tests():
    assert bitmask([0,40,70,100,np.nan],70).tolist()==[4,1,2,2,4]
    assert category(1|2)=="mixed" and category(2|4)=="unknown" and category(0)=="not_detected"
    print("Size partition and unknown-event tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("raw","out","prior","baseline"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.raw,a.out,a.prior,a.baseline)
