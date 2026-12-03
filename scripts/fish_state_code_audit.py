"""Audit public categorical state codes, without reconstructing locations.

Only categorical labels and aggregate counts; never export fish identifiers,
coordinates, a mapping to actual locations, or individual histories.
"""
import argparse,json,re
from collections import Counter,defaultdict
from pathlib import Path
from fish_flow_history import acquire,strict_dates,present,DAY,write

def audit(rows):
    days,fmt=strict_dates([r["Date"] for r in rows],"fish")
    groups=defaultdict(set);counts=Counter();fish=defaultdict(set)
    capture=Counter()
    for r,d in zip(rows,days):
        code=str(r["Location"]).strip() if present(r["Location"]) else None
        counts[code]+=1;fish[code].add(r["FishID"])
        groups[r["FishID"],d].add(code)
        capture[str(r["CaptureLoc"]).strip()]+=1
    def safe_label(x):
        if x is None:return "[missing]"
        if re.fullmatch(r"[A-Za-z0-9 _.-]{1,40}",x):return x
        return "[nonstandard categorical label]"
    labels=[{"code":safe_label(k),"rows":v,"individual_count":len(fish[k])} for k,v in counts.items()]
    labels.sort(key=lambda z:(z["code"],z["rows"]))
    # Check whether 12 codes plus an extra explicitly nonspatial state
    # exist, without assigning biological meanings to numeric codes.
    active={k for k in counts if k is not None}
    extra=active-{str(i) for i in range(1,13)}
    canonical={str(i) for i in range(1,13)}
    pattern="numeric_1_to_12_plus_extra" if canonical<active and len(extra)==1 else "other"
    out={"rows":len(rows),"fish_days":len(groups),"individuals":len({r["FishID"] for r in rows}),
         "date_format":fmt,"range":[min(days).isoformat(),max(days).isoformat()],
         "nonmissing_state_count":len(active),"code_counts":labels,
         "capture_code_count":len(capture),"numeric_pattern":pattern,
         "single_state_days":sum(len(v)==1 and None not in v for v in groups.values()),
         "ambiguous_days":sum(len(v)>1 for v in groups.values()),
         "scope":"public codebook audit only; no mapping of codes to actual locations, no movement inference"}
    return out

def run(out):
    rows=acquire("fish")
    result=audit(rows)
    out.mkdir(parents=True,exist_ok=True)
    write(out/"state_code_audit.json",result)
    print("STATE_CODE_AUDIT "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.out)
