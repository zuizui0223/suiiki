"""Close annual chronology test; diagnose complete donor flow opportunity
and freeze a new seasonal survey frame without choosing cases by outcome.
No new hydrology downloads, no effect regression.
"""
import argparse,csv,gzip,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from rivfishtime_eu_network import load_frame,rebuild_events,COUNTRIES
from rivfishtime_frame import geo,gkey,R,MIN_KM,MAX_KM,MAX_EDGES,write
from rivfishtime_dryver_temporal import monthly_index,MODES

RISK_SHA="ddab1dc5e8723d31db7c70e88e088754e89d78784067b8480132d00e854fd44c"
PATH_SHA="d0b0c9dd0fce0c4c40615f24fe76b2cdfcf25077464f16f2bcee4e013fae9be8"
STATIC_SHA="6715b9a972683f000f67bc7d633846d21680690f790d0c48ef423de228625ed0"
LAGS=(2,3)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def emit(k,v):print(k+" "+json.dumps(v,allow_nan=False),flush=True)

def describe(d):
    n=len(d)
    return {"rows":n,"later_detected":int(d.later_detected.sum()),"rate":float(d.later_detected.mean()) if n else None,
            "target_sites":int(d.target_site.nunique()),"target_intervals":int(d.target_interval.nunique()),
            "basins":int(d.basin.nunique()),"sources":int(d.source_id.nunique()),"species":int(d.species.nunique())}

def annual(src,static,out):
    a=src/"temporal_risk_support.csv.gz";b=static/"species_network_candidates.csv.gz"
    if sha(a)!=RISK_SHA or sha(b)!=STATIC_SHA:raise ValueError("Frozen risk artifact hash mismatch")
    d=pd.read_csv(a,dtype={"target_series":str,"species":str})
    z=pd.read_csv(b,dtype={"target_series":str,"species":str,"target_site":str,"source_id":str,"basin":str})
    key=["target_series","year","quarter","species"]
    if len(d)!=93830 or len(z)!=93830 or d.duplicated(key).any() or z.duplicated(key).any():
        raise ValueError("Risk identity mismatch")
    z=z[key+["target_site","target_interval","source_id","basin","country","protocol","unit","prior_target_surveys",
       "prior_target_detection_fraction","richness0","min_geographic_km","donors","later_detected"]]
    d=d.merge(z,on=key,how="outer",validate="one_to_one",indicator=True,suffixes=("","_static"))
    if not d._merge.eq("both").all() or not d.later_detected.eq(d.later_detected_static).all() or not d.donors.eq(d.donors_static).all():
        raise ValueError("Cross-model fish risk set or outcome mismatch")
    if int(d.later_detected.sum())!=12501:raise ValueError("Frozen detections changed")
    for k in ("actual","reverse","pooled"):
        if not d[k+"_lower"].isin([0,1]).all() or not d[k+"_upper"].isin([0,1]).all() or (d[k+"_lower"]>d[k+"_upper"]).any():
            raise ValueError("Invalid opportunity bounds")
    if (d.actual_lower>d.pooled_lower).any() or (d.reverse_lower>d.pooled_lower).any():
        raise ValueError("Ordered support outside pooled support")
    q=d[d.unknown_donors.eq(0)].copy()
    if len(q)!=22093 or int(q.later_detected.sum())!=2680 or not q.actual_lower.eq(q.reverse_lower).all():
        raise ValueError("Frozen temporal receipt not reproduced")
    if not all(q[k+"_lower"].eq(q[k+"_upper"]).all() for k in ("actual","reverse","pooled")):
        raise ValueError("Unresolved donor in complete subset")
    # Distinguish loss of continuous-flow proxy opportunities from order.
    # The pooled-only state can reflect endpoint/waiting restrictions, not
    # a special benefit of the actual ordering over another ordering.
    q["state"]=np.select([q.pooled_lower.eq(0),q.actual_lower.eq(0)],["no_pooled_path","pooled_only"],default="actual_supported")
    states={k:describe(q[q.state.eq(k)]) for k in ("no_pooled_path","pooled_only","actual_supported")}
    # Outcome-neutral exact strata: same target time series, species,
    # sampling quarter and unit, with a pooled donor opportunity in both
    # states. Compare all repeated years, not a favorable chosen pair.
    # Only descriptive support: no causal/exposure coefficient fitted.
    pooled=q[q.pooled_lower.eq(1)].copy()
    group=["target_series","species","quarter","unit"]
    status=pooled.groupby(group).state.nunique()
    mixed=status[status>1].reset_index()[group]
    m=pooled.merge(mixed,on=group,how="inner",validate="many_to_one")
    counts=m.groupby(group).later_detected.nunique() if len(m) else pd.Series(dtype=int)
    matched={"mixed_strata":len(mixed),"outcome_variable_strata":int((counts>1).sum()),
             "all":describe(m),"pooled_only":describe(m[m.state.eq("pooled_only")]),
             "actual_supported":describe(m[m.state.eq("actual_supported")])}
    # Retain original support threshold (>=100 outcomes per class) as a
    # deliberately conservative *exposure group* check for further fit.
    # This is a post-result diagnosis, not a new confirmatory threshold.
    state_gate=all(states[k]["later_detected"]>=100 and states[k]["rows"]-states[k]["later_detected"]>=100 and states[k]["basins"]>=20
                   for k in ("pooled_only","actual_supported"))
    result={"all_complete":describe(q),"states":states,"pooled_opportunity_comparable_strata":matched,
            "support_for_new_binary_exposure_model":state_gate,
            "order_contrasts_complete_donors":0,
            "scope":"post-result descriptive support audit of fixed annual candidates; no regression, no observed passage, no causal effect"}
    write(out/"annual_opportunity_audit.json",result);emit("ANNUAL_OPPORTUNITY_AUDIT",result)

def qnum(y,q):return 4*y+q-1
def yq(n):return divmod(n,4)[0],divmod(n,4)[1]+1
def complete_months(y,q,lag):
    # Exclude both endpoint quarters; 2-quarter lag = 3 full months;
    # 3-quarter lag = 6 full months, relative to Jan 1981.
    a=(y-1981)*12+3*q
    n=3*(lag-1)
    return a,n,0<=a and a+n<=468

def seasonal(frame,src,out,work):
    rec,_,_=load_frame(frame)
    md,ev=rebuild_events(rec,work)
    old=src/"native_paths.jsonl.gz"
    if sha(old)!=PATH_SHA:raise ValueError("Frozen annual path artifact mismatch")
    paths={}
    with gzip.open(old,"rt",encoding="utf-8") as f:
        for line in f:
            z=json.loads(line);key=(z["series_a"],z["series_b"])
            if key in paths:raise ValueError("Duplicate annual native path")
            paths[key]=z
    if len(paths)!=38710:raise ValueError("Annual path count changed")
    series=sorted({k[0] for k in ev});groups=defaultdict(list);slots=defaultdict(dict)
    for ts in series:groups[gkey(md[ts])].append(ts)
    for (ts,y,q),e in ev.items():slots[ts][qnum(y,q)]=e
    repeats={}
    for ts in series:
        for n,a in slots[ts].items():
            for lag in LAGS:
                b=slots[ts].get(n+lag)
                if b is not None and a["unit"]==b["unit"]:repeats[(ts,n,lag)]=(a,b)
    stats=Counter();target=defaultdict(set);realm_counts=defaultdict(Counter)
    endpoint=set();eu_pairs=set();all_pairs=set();eu_native_pairs=set()
    # This is the same geographic candidate definition as annual, with
    # distinct explicitly preselected seasonal lags. No 1-quarter gaps:
    # no complete intervening month is identifiable from quarter dates.
    p=out/"seasonal_candidate_edges.csv.gz"
    with gzip.open(p,"wt",encoding="utf-8",newline="") as f:
        w=csv.writer(f);w.writerow(["source_series","target_series","year0","quarter0","year1","quarter1",
            "lag_quarters","distance_km","source_id","hydrobasin","protocol","target_country","source_country",
            "source_only_species_count","complete_intervening_months","native_month_period_supported","annual_native_path_status"])
        for g,ids in sorted(groups.items()):
            ids=sorted(ids)
            if len(ids)<2:continue
            x=np.array([geo((md[i]["Latitude"],md[i]["Longitude"])) for i in ids])
            pairs=cKDTree(x).query_pairs(2*math.sin(MAX_KM/(2*R)),output_type="ndarray")
            for i,j in pairs:
                u,v=ids[int(i)],ids[int(j)]
                if md[u]["SiteID"]==md[v]["SiteID"]:continue
                d=2*R*math.asin(min(1.,np.linalg.norm(x[i]-x[j])/2))
                if not MIN_KM<=d<=MAX_KM:continue
                pair=tuple(sorted((u,v)));path=paths.get(pair)
                europe=md[u]["Country"] in COUNTRIES and md[v]["Country"] in COUNTRIES
                pathstatus="outside_europe" if not europe else ("not_in_annual_pair_frame" if path is None else path["status"])
                for a,b in ((u,v),(v,u)):
                    for n in sorted(slots[a].keys()&slots[b].keys()):
                        for lag in LAGS:
                            k=(b,n,lag);ab=repeats.get(k)
                            if ab is None:continue
                            t0,t1=ab;s=slots[a][n]
                            if s["unit"]!=t0["unit"]:continue
                            y,q=yq(n);y1,q1=yq(n+lag)
                            _,months,period=complete_months(y,q,lag)
                            sp=s["species"]-t0["species"]
                            stats["directed_triplets"]+=1
                            if stats["directed_triplets"]>MAX_EDGES:raise ValueError("Frozen seasonal candidate workload cap")
                            stats[f"lag_{lag}_directed_triplets"]+=1
                            if sp:stats["nonempty_donor_inventory_triplets"]+=1
                            all_pairs.add(pair);endpoint.update((a,b));target[k].update(sp)
                            if europe:
                                eu_pairs.add(pair);stats["european_triplets"]+=1
                                stats["european_path_"+pathstatus]+=1
                                if period and path is not None and pathstatus in MODES and path.get("missing_prediction_reaches")==0:
                                    stats["european_triplets_reusable_native_path_and_months"]+=1
                                    eu_native_pairs.add(pair)
                            w.writerow([a,b,y,q,y1,q1,lag,f"{d:.6f}",*g,md[b]["Country"],md[a]["Country"],
                                        len(sp),months,int(period),pathstatus])
    support=defaultdict(lambda:{"rows":0,"later_detected":0,"sites":set(),"intervals":set(),"species":set(),"sources":set(),"basins":set(),"countries":set()})
    for (ts,n,lag),risk in sorted(target.items()):
        if not risk:continue
        a,b=repeats[(ts,n,lag)];z=md[ts];later=len(risk&b["species"])
        y,q=yq(n);_,_,period=complete_months(y,q,lag)
        labs=["all",f"lag_{lag}","realm_"+z["BioRealm"]]
        if z["Country"] in COUNTRIES:
            labs+=["european",f"european_lag_{lag}"]
            if period:labs+=["european_month_period",f"european_month_period_lag_{lag}"]
        if z["Country"]!="USA":labs.append("non_USA")
        for lab in labs:
            v=support[lab];v["rows"]+=len(risk);v["later_detected"]+=later
            v["sites"].add(z["SiteID"]);v["intervals"].add((ts,n,lag));v["species"].update(risk)
            v["sources"].add(z["SourceID"]);v["basins"].add(z["HydroBasin"]);v["countries"].add(z["Country"])
    def compact(v):return {k:(sorted(a) if k=="countries" else len(a) if isinstance(a,set) else a) for k,a in v.items()}
    result={"repeat_intervals_before_neighbor_requirement":dict(Counter(str(k[2]) for k in repeats)),
            "counts":dict(stats),"candidate_endpoints":len(endpoint),"candidate_static_pairs":len(all_pairs),
            "european_static_pairs":len(eu_pairs),"european_pairs_in_annual_native_frame":len(eu_pairs&set(paths)),
            "european_reusable_native_pairs_with_month_support":len(eu_native_pairs),
            "risk_support":{k:compact(v) for k,v in support.items()},
            "candidate_edges_sha256":sha(p),"lags_quarters":list(LAGS),
            "scope":"new 2/3-quarter transitions from same published survey data, not independent studies; no dynamic exposure assigned or effect fit"}
    write(out/"seasonal_frame_receipt.json",result);emit("SEASONAL_FRAME",result)

def tests():
    assert yq(qnum(2000,4)+2)==(2001,2)
    assert complete_months(1981,1,2)==(3,3,True)
    assert complete_months(1981,4,3)==(12,6,True)
    assert not complete_months(2019,4,2)[2]
    print("Seasonal quarter alignment and complete intervening month tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("frame","temporal","static","out","work"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:
        a.out.mkdir(parents=True,exist_ok=True);a.work.mkdir(parents=True,exist_ok=True)
        annual(a.temporal,a.static,a.out)
        seasonal(a.frame,a.temporal,a.out,a.work)
