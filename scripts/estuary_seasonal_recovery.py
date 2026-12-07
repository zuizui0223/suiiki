"""Post-result seasonal diagnostic with identical beach-seine gear and stations.
Do not rerun the earlier recovery models. Use the frozen result artifact and
exact source hashes. Three non-overlapping four-month blocks.
"""
import argparse,hashlib,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import estuary_drought_recovery as src
BLOCKS={"Jan-Apr":(1,2,3,4),"May-Aug":(5,6,7,8),"Sep-Dec":(9,10,11,12)}
SPECIES=("Splittail","Largemouth Bass","Sacramento Sucker","Bluegill","Redear Sunfish","Chinook Salmon")
def require(b,msg):
    if not b:raise ValueError(msg)
def summarize(q):
    states=Counter(r["state"] for r in q)
    decline=[r for r in q if r["pre"]>r["drought"] and r["pre"]>0]
    # Purely descriptive absolute-scale sensitivity, not a biological
    # or significance threshold: both changes at least 1 percentage point.
    decline1=[r for r in q if r["pre"]-r["drought"]>=.01-1e-12]
    return {"rows":len(q),"states":dict(states),"declines":len(decline),
        "rebounds":sum(r["recovery"]>r["drought"] for r in decline),
        "restored":sum(r["recovery"]>=r["pre"] for r in decline),
        "declines_ge_1pp":len(decline1),"rebounds_ge_1pp_among_declines_ge_1pp":sum(r["recovery"]-r["drought"]>=.01-1e-12 for r in decline1),
        "median_drought_change_pp":float(np.median([r["drought_change_pp"] for r in q])) if q else None,
        "median_recovery_change_pp":float(np.median([r["recovery_change_pp"] for r in q])) if q else None}
def compare_previous(prior,expected):
    p=prior/"recovery_summary.json";j=json.loads(p.read_text());r=json.loads(expected.read_text())
    require(j["frames"]==r["frames"] and j["support"]==r["support"] and j["summaries"]==r["summaries"],"Archived source receipt changed")
    old=j["results"];primary=[x for x in old if x["mode"]=="all_years" and x["season"]=="shared_fall"]
    require(primary==r["primary"],"Archived primary trajectories changed")
    out=[]
    for mode in ("all_years","half_each_phase"):
        a={(x["cycle"],x["species"]):x for x in old if x["program"]=="DJFMP" and x["season"]=="shared_fall" and x["mode"]==mode}
        b={(x["cycle"],x["species"]):x for x in old if x["program"]=="DJFMP" and x["season"]=="program_all_months" and x["mode"]==mode}
        require(set(a)==set(b) and len(a)==18,"Earlier species-cycle identity")
        rows=[]
        for k in sorted(a):
            f,y=a[k],b[k]
            rows.append({"cycle":k[0],"species":k[1],"fall_state":f["state"],"all_months_state":y["state"],
                "fall_drought_change_pp":f["drought_change_pp"],"all_months_drought_change_pp":y["drought_change_pp"],
                "fall_recovery_change_pp":f["recovery_change_pp"],"all_months_recovery_change_pp":y["recovery_change_pp"]})
        out.append({"mode":mode,"rows":rows,"state_changed":sum(x["fall_state"]!=x["all_months_state"] for x in rows),
            "recovery_sign_changed":sum(np.sign(x["fall_recovery_change_pp"])!=np.sign(x["all_months_recovery_change_pp"]) for x in rows),
            "opposite_recovery_both_ge_1pp":sum(x["fall_recovery_change_pp"]*x["all_months_recovery_change_pp"]<0 and min(abs(x["fall_recovery_change_pp"]),abs(x["all_months_recovery_change_pp"]))>=1-1e-12 for x in rows)})
    return {"archived_summary_sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"paired_fall_vs_all_months":out}
def seasonal(d,ph):
    g=d.groupby(["station","month","year"],sort=True)[list(SPECIES)].mean()
    n=d.groupby(["station","month","year"]).size()
    results=[];support=[]
    for cyc in (3,4,5):
        phase=ph[cyc];years=set(sum(phase.values(),[]));require(years<=set(d.year),"Missing source year")
        q=g[g.index.get_level_values("year").isin(years)]
        complete=q.groupby(level=["station","month"]).size()
        complete=complete[complete==len(years)]
        by={str(s):set(int(m) for m in a.index.get_level_values("month")) for s,a in complete.groupby(level="station")}
        # Primary: at least two observed months from EVERY four-month block
        # for every year; sensitivity: all twelve months. Fixed site set
        # across all seasons within an event; no selection using outcomes.
        for minimum in (2,4):
            sites=sorted(s for s,mm in by.items() if all(len(mm&set(m))>=minimum for m in BLOCKS.values()))
            sup={"cycle":cyc,"minimum_months_per_block":minimum,"stations":len(sites),"site_ids":sites,
                "months_per_block":{k:sum(len(by[s]&set(m)) for s in sites) for k,m in BLOCKS.items()},
                "status":"OK" if len(sites)>=5 else "INSUFFICIENT_STATIONS","phase_years":phase}
            support.append(sup)
            if sup["status"]!="OK":continue
            for name,months in BLOCKS.items():
                mm={(s,m) for s in sites for m in by[s]&set(months)}
                z=q.loc[[ (str(s),int(m)) in mm for s,m,y in q.index]]
                require(len(z)==len(mm)*len(years),"Incomplete matched station-month years")
                # Equal years within month, months within station, stations
                # within block, making station weights equal across seasons.
                v={}
                for k,yy in phase.items():
                    a=z[z.index.get_level_values("year").isin(yy)].groupby(level=["station","month"]).mean()
                    require(len(a)==len(mm),"Phase support mismatch")
                    v[k]=a.groupby(level="station").mean().mean()
                for sp in SPECIES:
                    r=src.trajectory(float(v["pre"][sp]),float(v["drought"][sp]),float(v["recovery"][sp]))
                    results.append({"cycle":cyc,"minimum_months_per_block":minimum,"block":name,"species":sp,**r})
    return results,support
def run(raw,prior,expected,out):
    out.mkdir(parents=True,exist_ok=True)
    earlier=compare_previous(prior,expected);src.write(out/"prior_comparison.json",earlier)
    src.emit("SEASON_PRIOR_COMPARISON",earlier)
    # Only two pinned files needed, no FMWT reanalysis.
    src.PINS={k:v for k,v in src.PINS.items() if not k.startswith("FMWT")}
    src.obtain(raw);ph=src.phases(raw)
    d,frame=src.beach(raw)
    expected_frame=json.loads(expected.read_text())["frames"]["DJFMP"]
    require(frame==expected_frame and set(d.columns)-{"station","year","month"}==set(SPECIES),"Frozen beach frame changed")
    # Report source taxonomy candidates; no silent reclassification of
    # unresolved Mississippi silverside or changes to the six-species set.
    import zipfile
    with zipfile.ZipFile(raw/"DJFMP Beach Seine Survey - EDI dataset.zip") as z:
        tx=src.zcsv(z,"DJFMP_Fish_Taxonomy.csv",["OrganismCode","CommonName","Genus","Species"])
    candidate=tx[src.norm(tx.CommonName).str.contains("silverside")|src.norm(tx.Genus).eq("menidia")].drop_duplicates()
    tax_audit=json.loads(candidate.to_json(orient="records"));src.emit("SEASON_SILVERSIDE_TAXONOMY",tax_audit)
    results,support=seasonal(d,ph)
    summaries=[]
    for minimum in (2,4):
        for block in BLOCKS:
            q=[r for r in results if r["minimum_months_per_block"]==minimum and r["block"]==block]
            summaries.append({"minimum_months_per_block":minimum,"block":block,**summarize(q)})
    paired=[]
    for minimum in (2,4):
        index={(r["cycle"],r["species"],r["block"]):r for r in results if r["minimum_months_per_block"]==minimum}
        for cyc in (3,4,5):
            for sp in SPECIES:
                q=[index.get((cyc,sp,k)) for k in BLOCKS]
                if not all(q):continue
                paired.append({"minimum_months_per_block":minimum,"cycle":cyc,"species":sp,
                    "states":{r["block"]:r["state"] for r in q},
                    "drought_change_pp":{r["block"]:r["drought_change_pp"] for r in q},
                    "recovery_change_pp":{r["block"]:r["recovery_change_pp"] for r in q},
                    "opposite_season_recovery":min(r["recovery_change_pp"] for r in q)<0<max(r["recovery_change_pp"] for r in q),
                    "opposite_recovery_ge_1pp":min(r["recovery_change_pp"] for r in q)<=-1+1e-12 and max(r["recovery_change_pp"] for r in q)>=1-1e-12})
    counts=[{"minimum_months_per_block":m,"pairs":sum(r["minimum_months_per_block"]==m for r in paired),
        "opposite_season_recovery":sum(r["minimum_months_per_block"]==m and r["opposite_season_recovery"] for r in paired),
        "opposite_recovery_ge_1pp":sum(r["minimum_months_per_block"]==m and r["opposite_recovery_ge_1pp"] for r in paired)} for m in (2,4)]
    summary={"scope":"Post-result seasonal diagnostic. One estuary, same gear, same sites across seasons within event; observed detections, not corrected abundance, survival or causal season effect. Calendar blocks not independent; repeated species/events; no p-values.","support":support,"summaries":summaries,"paired_counts":counts,"paired":paired,"results":results,"prior_comparison":earlier,"silverside_taxonomy_candidates":tax_audit}
    src.write(out/"seasonal_summary.json",summary)
    pd.DataFrame(results).to_csv(out/"species_cycle_season.csv",index=False)
    src.emit("SEASON_SUPPORT",support);src.emit("SEASON_SUMMARY",summaries);src.emit("SEASON_PAIRED_COUNTS",counts);src.emit("SEASON_PAIRED",paired)
def tests():
    # Every species has one constructed event/stratum/year. The strict
    # all-month common support produces equal site weights and recovery.
    years=list(range(1,10));ph={i:{"pre":[3*i-2],"drought":[3*i-1],"recovery":[3*i]} for i in (3,4,5)}
    rows=[]
    for y in range(7,16):
        for st in range(5):
            for m in range(1,13):
                rows.append({"station":str(st),"year":y,"month":m,**{sp:int(y%3!=2) for sp in SPECIES}})
    q,s=seasonal(pd.DataFrame(rows),ph)
    assert len(q)==108 and all(x["stations"]==5 for x in s)
    assert summarize(q)["restored"]==108
    print("Common-season support and recovery tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("raw","prior","expected","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.raw,a.prior,a.expected,a.out)
