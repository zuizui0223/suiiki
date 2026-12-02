"""Predeclared first-wave lake-outlet landscape analysis (exploratory).
Area/turnover is defined for every readable window, even when anchors are insufficient.
No lake-polygon mask, biological movement data or ocean/frozen-water correction is assumed.
"""
import argparse
import csv
import hashlib
import itertools
import json
import re
import traceback
from pathlib import Path

import numpy as np

from pilot import SITES, annual, area_rows, fraction, get_anchors, read_month


def tile_bbox(tile):
    match = re.fullmatch(r"(\d+)([EW])_(\d+)([NS])", tile)
    if not match:
        raise ValueError(f"Unrecognized tile {tile}")
    x, ew, y, ns = match.groups()
    x = int(x) * (-1 if ew == "W" else 1)
    y = int(y) * (-1 if ns == "S" else 1)
    return (x, y-10, x+10, y)


def read_window(tiles, bbox, year, month):
    if not tiles:
        raise ValueError("No tile IDs (dateline mosaic not supported)")
    if len(tiles) == 1:
        a, t, meta = read_month(tiles[0], bbox, year, month)
        return a, t, [meta]
    parts = []
    for tile in tiles:
        w,s,e,n = tile_bbox(tile)
        b = (max(w,bbox[0]), max(s,bbox[1]), min(e,bbox[2]), min(n,bbox[3]))
        if b[0] >= b[2] or b[1] >= b[3]:
            continue
        a,t,meta = read_month(tile,b,year,month)
        parts.append((a,t,meta))
    if not parts:
        raise ValueError("No nonempty tile intersections")
    dx, _, _, _, dy, _ = parts[0][1]
    left = min(t[2] for a,t,m in parts)
    top = max(t[5] for a,t,m in parts)
    right = max(t[2]+a.shape[1]*dx for a,t,m in parts)
    bottom = min(t[5]+a.shape[0]*dy for a,t,m in parts)
    h,w = round((bottom-top)/dy), round((right-left)/dx)
    if max(abs(left-bbox[0])/dx,abs(right-bbox[2])/dx,abs(top-bbox[3])/abs(dy),abs(bottom-bbox[1])/abs(dy)) > 2:
        raise ValueError("Mosaic extent mismatch")
    out = np.zeros((h,w),np.uint8)
    covered = np.zeros((h,w),bool)
    for a,t,m in parts:
        if not np.allclose([t[0],t[1],t[3],t[4]],[dx,0,0,dy],rtol=0,atol=1e-10):
            raise ValueError("Tile pixel grid mismatch")
        rf,cf=(t[5]-top)/dy,(t[2]-left)/dx
        r,c=round(rf),round(cf)
        if abs(rf-r)>1e-6 or abs(cf-c)>1e-6:
            raise ValueError("Tile origin off common grid")
        sl=np.s_[r:r+a.shape[0],c:c+a.shape[1]]
        if covered[sl].any():
            raise ValueError("Overlapping tile reads")
        out[sl]=a
        covered[sl]=True
    if not covered.all():
        raise ValueError("Mosaic has uncovered pixels")
    return out,(dx,0.,left,0.,dy,top),[m for a,t,m in parts]


def area(mask, weights):
    return float(np.count_nonzero(mask,axis=1) @ weights.ravel())


def div(a,b):
    return a/b if b>0 else None


def turnover(a,b,weights):
    # Three-state water data: 0 unknown, 1 observed nonwater, 2 observed water.
    unknown=(a==0)|(b==0)
    gain=area((a==1)&(b==2),weights)
    loss=area((a==2)&(b==1),weights)
    both=area((a==2)&(b==2),weights)
    uncertain=area(unknown,weights)
    uncertain_match_wet=area(unknown&(a!=1)&(b!=1),weights)
    U=gain+loss+both
    D=gain+loss
    union_upper=U+uncertain
    balanced=2*min(gain,loss)
    net=abs(gain-loss)
    return {
        "common_valid_fraction": 1-uncertain/(weights.sum()*a.shape[1]),
        "known_gain_km2":gain,"known_loss_km2":loss,"known_union_km2":U,
        "known_jaccard_dissimilarity":div(D,U),
        "known_balanced_component":div(balanced,U),
        "known_net_component":div(net,U),
        "known_balanced_share_of_change":div(balanced,D),
        "jaccard_lower":div(D,U+uncertain_match_wet),
        "jaccard_upper":div(D+uncertain,union_upper),
        "balanced_component_lower":div(balanced,union_upper),
    }


def median(values):
    v=[x for x in values if x is not None]
    return float(np.median(v)) if v else None


def bounds_test():
    # Exhaustive missing-value completions on a weighted 2x2 grid.
    a=np.array([[2,0],[1,0]],np.uint8)
    b=np.array([[1,2],[2,0]],np.uint8)
    weights=np.array([[1.],[2.]])
    r=turnover(a,b,weights)
    actual=[]
    for fill in itertools.product([1,2],repeat=3):
        aa,bb=a.copy(),b.copy()
        aa[a==0]=fill[:2]
        bb[b==0]=fill[2:]
        x=turnover(aa,bb,weights)
        actual.append(x)
    assert np.isclose(r["jaccard_lower"],min(x["known_jaccard_dissimilarity"] for x in actual))
    assert np.isclose(r["jaccard_upper"],max(x["known_jaccard_dissimilarity"] for x in actual))
    assert r["balanced_component_lower"]<=min(x["known_balanced_component"] for x in actual)+1e-12
    assert np.isclose(r["known_balanced_component"]+r["known_net_component"],r["known_jaccard_dissimilarity"])
    print("Weighted turnover bounds self-test passed.",flush=True)


def process(site,tiles,bbox):
    years={}
    ref=None
    manifest=[]
    for year in (2022,2023,2024):
        frames=[]
        for month in range(1,13):
            a,t,parts=read_window(tiles,bbox,year,month)
            if ref is None:
                ref=(a.shape,t)
            if a.shape!=ref[0] or not np.allclose(t,ref[1],rtol=0,atol=1e-10):
                raise ValueError("Nonidentical monthly grid")
            frames.append(a)
            manifest.append({"year":year,"month":month,"parts":parts,
                             "mosaic_sha256":hashlib.sha256(a.tobytes()).hexdigest()})
        years[year]=np.stack(frames)
        print(f"{site} {year}: 12 months read",flush=True)
    weights=area_rows(ref[0],ref[1])
    physical=[]
    transitions=[]
    prev=None
    prev_date=None
    for year in (2023,2024):
        for month,a in enumerate(years[year],1):
            date=f"{year}-{month:02d}"
            physical.append({"date":date,
              "known_fraction":1-area(a==0,weights)/(weights.sum()*a.shape[1]),
              "water_area_lower_km2":area(a==2,weights),
              "water_area_upper_km2":area(a!=1,weights)})
            if prev is not None:
                transitions.append({"from":prev_date,"to":date,**turnover(prev,a,weights)})
            prev,prev_date=a,date
    highcov=[r for r in transitions if r["common_valid_fraction"]>=.95 and r["known_union_km2"]>0]
    result={"status":"physical_ok","site":site,"tiles":tiles,"bbox":bbox,
       "source_attribution":"EC JRC/Google","months":manifest,"monthly":physical,
       "transitions":transitions,
       "summary":{"n_transition":len(transitions),"n_highcoverage_transition":len(highcov),
          "median_known_turnover_highcoverage":median([r["known_jaccard_dissimilarity"] for r in highcov]),
          "median_known_balanced_share_highcoverage":median([r["known_balanced_share_of_change"] for r in highcov]),
          "median_balanced_component_lower":median([r["balanced_component_lower"] for r in transitions]),
          "n_positive_balanced_component_lower":sum((r["balanced_component_lower"] or 0)>0 for r in transitions),
          "n_highcoverage_balanced_gt_net":sum(r["known_balanced_component"]>r["known_net_component"] for r in highcov)},
       "connectivity":{}}
    try:
        anchors=get_anchors(years.pop(2022))
    except ValueError as exc:
        result["anchor_status"]="insufficient"
        result["anchor_reason"]=str(exc)
        return result
    result["anchor_status"]="ok"
    result["anchor_n"]=len(anchors)
    for year in (2023,2024):
        for adj in (1,2):
            low,ld,ls=annual(years[year],anchors,ref[1],adj,False)
            high,hd,hs=annual(years[year],anchors,ref[1],adj,True)
            if (ld&~hd).any() or (ls&~hs).any():
                raise AssertionError("Missingness nesting violated")
            # Pair-specific set bounds, not difference of marginal fractions.
            lo=fraction(ls&~hd)
            hi=fraction(hs&~ld)
            result["connectivity"][f"{year}_{adj*4}"]={
              "known_gap":fraction(ls&~ld),"pairwise_gap_lower":lo,"pairwise_gap_upper":hi,
              "known_chronological_fraction":low["chronological_terminal_fraction"],
              "known_static_fraction":low["static_union_terminal_fraction"],
              "known_chronology_minus_shuffled":low["chronological_minus_shuffled_mean"]}
            if not lo-1e-12<=fraction(ls&~ld)<=hi+1e-12:
                raise AssertionError("Pairwise bound violated")
    return result


def run(args):
    bounds_test()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.shard=="pilot":
        sites=[{"site":name,"tiles":[tile],"bbox":bbox,"pilot":True}
               for name,(tile,bbox) in SITES.items()]
    else:
        with args.sample.open(newline="") as f:
            rows=[r for r in csv.DictReader(f) if r["first_wave"].lower()=="true"]
        if len(rows)!=54:
            raise ValueError(f"Expected frozen 54 sample, got {len(rows)}")
        rows=rows[int(args.shard)::18]
        sites=[{"site":r["lake_id"],"tiles":r["tiles"].split(";") if r["tiles"] else [],
                "bbox":[float(r[k]) for k in ("west","south","east","north")],
                "sample":r,"pilot":False} for r in rows]
    statuses=[]
    for row in sites:
        site=row["site"]
        try:
            result=process(site,row["tiles"],row["bbox"])
            status={"site":site,"status":result["status"],"anchor_status":result["anchor_status"],
                    "anchor_n":result.get("anchor_n"),"summary":result["summary"],
                    "connectivity":result["connectivity"]}
        except Exception as exc:
            traceback.print_exc()
            result={"site":site,"status":"error","reason":str(exc)}
            status=result.copy()
        result.update({"selection":row})
        status.update({"selection":row})
        (args.out/f"site_{site}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        statuses.append(status)
        print("SITE_RESULT "+json.dumps(status,allow_nan=False),flush=True)
    (args.out/f"status_{args.shard}.json").write_text(json.dumps(statuses,indent=2,allow_nan=False)+"\n")


def summarize(folder):
    rows=[r for p in sorted(folder.glob("**/status_*.json")) for r in json.loads(p.read_text())]
    sample=[r for r in rows if not r["selection"]["pilot"]]
    pilot=[r for r in rows if r["selection"]["pilot"]]
    ok=[r for r in sample if r["status"]=="physical_ok"]
    anchored=[r for r in ok if r["anchor_status"]=="ok"]
    if len({r["site"] for r in sample})!=len(sample):
        raise ValueError("Duplicate lake IDs in output")
    result={"expected_sample_n":54,"reported_sample_n":len(sample),
      "physical_success_n":len(ok),"anchor_success_n":len(anchored),
      "error_n":len(sample)-len(ok),"errors":[{"site":r["site"],"reason":r.get("reason")} for r in sample if r["status"]=="error"],
      "pilot":pilot,
      "descriptive_not_weighted_population_estimate":{
          "median_site_median_known_turnover_highcoverage":median([r["summary"]["median_known_turnover_highcoverage"] for r in ok]),
          "median_site_median_known_balanced_share_highcoverage":median([r["summary"]["median_known_balanced_share_highcoverage"] for r in ok]),
          "sites_with_positive_lower_balanced_at_least_once":sum(r["summary"]["n_positive_balanced_component_lower"]>0 for r in ok),
          "anchor_site_years_4neighbor_with_positive_pairwise_gap_lower":sum(v["pairwise_gap_lower"]>0 for r in anchored for k,v in r["connectivity"].items() if k.endswith("_4")),
          "anchor_site_years_4neighbor_evaluated":sum(k.endswith("_4") for r in anchored for k in r["connectivity"])},
      "by_continent":{c:{"reported":sum(r["selection"]["sample"]["continent"]==c for r in sample),
           "physical_success":sum(r["selection"]["sample"]["continent"]==c for r in ok),
           "anchor_success":sum(r["selection"]["sample"]["continent"]==c for r in anchored)}
        for c in sorted({r["selection"]["sample"]["continent"] for r in sample})}}
    (folder/"wave_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("WAVE_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--sample",type=Path)
    p.add_argument("--shard",default="0")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--summarize",action="store_true")
    a=p.parse_args()
    if a.summarize:
        summarize(a.out)
    else:
        run(a)
