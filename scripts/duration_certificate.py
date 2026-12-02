"""Conservative continuous-duration certificates from archived capacity intervals.
No new raster access, no frontier enumeration, no empirical movement estimate.
"""
import argparse
import calendar
import itertools
import json
from fractions import Fraction as F
from pathlib import Path
from statistics import median

CAP=F(4)
EPSILONS=tuple(F(x) for x in ("0.025","0.05","0.10","0.15","0.20","0.25"))
EXPECTED_IDS={"10196","10363","118091","1525","1614","1628","940"}

def f(x):
    # Original interval endpoints are dyadic bisection budgets; preserve
    # their exact finite decimal values instead of adding a rounding margin.
    return F(str(x))

def tolerance(L,H,v):
    if not 0<L<=v<=H:raise ValueError("Interval does not contain nominal speed")
    return min(1-L/v,H/v-1)

def speed_band(L,H,e):
    if not 0<=e<1:raise ValueError("Duration tolerance outside domain")
    a=L/(1-e);b=H/(1+e)
    return (a,b) if a<=b else None

def calendar_durations(window):
    y,m=map(int,window.split("-"))
    days=[]
    for j in range(6):
        z=m-1+j
        days.append(calendar.monthrange(y+z//12,z%12+1)[1])
    return [F(6*d,sum(days)) for d in days]

def certifies(L,H,v,durations):
    return all(L<=v*w<=H for w in durations)

def record(r):
    if r["inner_end_km"] is None:raise ValueError("Expected finite archived intervals")
    L,H=f(r["inner_start_km"]),f(r["inner_end_km"])
    e=tolerance(L,H,CAP)
    opt=(H+L)/2;opt_e=(H-L)/(H+L)
    assert tolerance(L,H,opt)==opt_e and opt_e>=e
    days=calendar_durations(r["window"])
    assert sum(days)==6
    # Bounds hold regardless of whether day counts follow slots or
    # snapshots, and even when the two orders use different allocations.
    day_ok=certifies(L,H,CAP,days)
    day_e=max(abs(w-1) for w in days)
    # Save per-witness sufficient symmetric boxes. Not necessary bounds.
    return {**r,"fixed4_epsilon_lower":float(e),
            "fixed4_epsilon_exact":str(e),
            "optimized_epsilon_lower":float(opt_e),
            "optimized_epsilon_exact":str(opt_e),
            "center_capacity":float(opt),
            "calendar_durations":[str(w) for w in days],
            "calendar_max_deviation":float(day_e),
            "calendar_certified_at4":day_ok,
            "calendar_speed_band":([float(L/min(days)),float(H/max(days))]
                if L/min(days)<=H/max(days) else None),
            "boxes":{str(float(x)):{"at4":bool(e>=x),
                          "any_constant_capacity_band":None if speed_band(L,H,x) is None
                          else [float(v) for v in speed_band(L,H,x)]} for x in EPSILONS}}

def tests():
    L,H=F(3),F(5)
    assert tolerance(L,H,F(4))==F(1,4)
    assert speed_band(L,H,F(1,4))==(F(4),F(4))
    assert speed_band(L,H,F(1,3)) is None
    # Fixed-sum duration allocations in a 2-layer toy world.
    ds=[(F(3),F(3)),(F(4),F(1))]
    def ok(w,v):return any(all(d[i]<=v*w[i] for i in range(2)) for d in ds)
    assert ok((F(3,4),F(5,4)),F(4)) and ok((F(5,4),F(3,4)),F(4))
    for k in range(51):
        w=F(3,4)+F(k,100)
        assert ok((w,2-w),F(4))
    assert len(calendar_durations("2024-01"))==6
    assert calendar_durations("2024-01")[1]>calendar_durations("2023-01")[1]
    print("Continuous duration certificate algebra tests passed")

def summarize(rows):
    out={"witnesses":len(rows),"sites":len({r["site"] for r in rows}),
         "fixed4_epsilon_lower_median":median([r["fixed4_epsilon_lower"] for r in rows]) if rows else None,
         "optimized_epsilon_lower_median":median([r["optimized_epsilon_lower"] for r in rows]) if rows else None,
         "calendar_certified_witnesses":sum(r["calendar_certified_at4"] for r in rows),
         "calendar_certified_sites":len({r["site"] for r in rows if r["calendar_certified_at4"]}),
         "boxes":{}}
    for e in EPSILONS:
        k=str(float(e));p=[r for r in rows if r["boxes"][k]["at4"]];q=[r for r in rows if r["boxes"][k]["any_constant_capacity_band"] is not None]
        out["boxes"][k]={"fixed4_witnesses":len(p),"fixed4_sites":len({r["site"] for r in p}),
                         "any_capacity_witnesses":len(q),"any_capacity_sites":len({r["site"] for r in q})}
    return out

def run(src,out):
    tests()
    raw=json.loads((src/"interval_witnesses.json").read_text())
    key=lambda r:(r["site"],r["window"],tuple(r["alternative"]),tuple(r["pair"]))
    if len(raw)!=136 or len({key(r) for r in raw})!=136 or {r["site"] for r in raw}!=EXPECTED_IDS:
        raise ValueError("Incomplete or duplicate frozen witnesses")
    rows=[record(r) for r in raw]
    result={"scope":"sufficient continuous-duration boxes on selected 4-km reversal panel; not exact EOG envelopes",
            "nominal_capacity":4,"fixed_total_duration":6,"results":{}}
    for name,subset in {
        "all":rows,"capacity_only":[r for r in rows if r["capacity_only"]],
        "matched":[r for r in rows if r["matched"]],
        "matched_capacity_only":[r for r in rows if r["matched"] and r["capacity_only"]],
        "block":[r for r in rows if r["block"]]
    }.items():result["results"][name]=summarize(subset)
    out.mkdir(parents=True,exist_ok=True)
    (out/"duration_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (out/"duration_witnesses.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    print("DURATION_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.input,a.out)
