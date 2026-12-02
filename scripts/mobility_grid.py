"""All 126 original lake-outlet IDs, fixed equal-duration capacity grid.

Post-holdout analysis, not independent confirmation. At other budgets the
whole original sample is searched, including sites with no reversal at 4 km.
"""
import argparse
import json
import traceback
from pathlib import Path
import numpy as np
from handoff_sensitivity import Landscape
from order_holdout import load, OBS, ORDERS, ALT, BLOCK_ALT, capped_all
from rewiring_audit import unpack, match
from capacity_intervals import verify_anchor_and_input

GRID=(0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,None)
LABELS=tuple("unlimited" if v is None else str(v) for v in GRID)
EXPECTED_4={"all_23":(7,6),"block_1":(4,4),"matched":(4,3)}

def read_json(p):return json.loads(p.read_text())
def write_json(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
def mat(p,n):
    a=np.zeros((n,n),bool)
    for i,j in p:a[i,j]=True
    return a

def metrics(ol,oh,al,ah,common):
    # i->j actual-only and j->i alternative-only under EVERY missing-cell
    # completion. Upper set is a necessary condition, not joint feasibility.
    gain=ol&~ah
    loss=al&~oh
    low=gain&loss.T
    high=(oh&~al)&(ah&~ol).T
    assert not (low&~high).any()
    panel=common&common.T
    return {"reverse_lower":int(low.sum()),"reverse_upper":int(high.sum()),
            "capacity_only_lower":int((low&panel).sum()),
            "capacity_only_upper":int((high&panel).sum()),
            "swap_lower":bool(gain.any() and loss.any()),
            "equal_count_swap_lower":bool(gain.any() and loss.any() and
                ol.sum()==ah.sum() and oh.sum()==al.sum()),
            "pairs_lower":np.argwhere(low).tolist(),
            "capacity_only_pairs_lower":np.argwhere(low&panel).tolist()}

def window(lo,hi,tr,an,old):
    n=len(an);off=~np.eye(n,dtype=bool)
    raw={tuple(r["order"]):r for r in old["order_records"]}
    if set(raw)!=set(ORDERS) or len(old["order_records"])!=24:raise ValueError("Frozen order panel invalid")
    decoded={p:[mat(x,n) for x in unpack(r,n)] for p,r in raw.items()}
    l={p:z[0] for p,z in decoded.items()}
    h={p:z[1] for p,z in decoded.items()}
    L=Landscape(lo,an,tr);H=Landscape(hi,an,tr)
    for p in ORDERS:
        if not np.array_equal(l[p],L.reachable(p)&off) or not np.array_equal(h[p],H.reachable(p)&off):
            raise ValueError("Frozen unlimited reach differs")
    matched=[p for p in ALT if match(raw[OBS]["descriptor"],raw[p]["descriptor"])]
    if len(matched)!=old["n_matched_candidate"]:raise ValueError("Frozen matched panel differs")
    refs={"all_23":ALT,"block_1":BLOCK_ALT,"matched":matched if len(matched)>=4 else []}
    results={};previous=None
    for value,label in zip(GRID,LABELS):
        if value==0.:
            cl={p:np.zeros_like(off) for p in ORDERS};ch=cl
        elif value==4.:
            # Original exact decisions are reused at the frozen budget;
            # source hashes and unlimited matrices have already been verified.
            cl={p:z[2] for p,z in decoded.items()};ch={p:z[3] for p,z in decoded.items()}
        elif value is None:cl,ch=l,h
        else:
            cl=capped_all(L,l,off,cap=value)
            ch=cl if np.array_equal(lo,hi) else capped_all(H,h,off,cap=value)
        for p in ORDERS:
            if (cl[p]&~ch[p]).any() or (cl[p]&~l[p]).any() or (ch[p]&~h[p]).any():
                raise AssertionError("Uncertainty/unlimited nesting violated")
            if previous and ((previous[0][p]&~cl[p]).any() or (previous[1][p]&~ch[p]).any()):
                raise AssertionError("Capacity monotonicity violated")
        previous=cl,ch
        z={}
        for ref,ps in refs.items():
            if not ps:continue
            records=[]
            for p in ps:
                q=metrics(cl[OBS],ch[OBS],cl[p],ch[p],l[OBS]&l[p])
                records.append({"alternative":list(p),**q})
            z[ref]={
                "comparisons":len(ps),
                "reverse_lower_comparisons":sum(q["reverse_lower"]>0 for q in records),
                "reverse_upper_comparisons":sum(q["reverse_upper"]>0 for q in records),
                "capacity_only_lower_comparisons":sum(q["capacity_only_lower"]>0 for q in records),
                "capacity_only_upper_comparisons":sum(q["capacity_only_upper"]>0 for q in records),
                "swap_lower_comparisons":sum(q["swap_lower"] for q in records),
                "equal_count_swap_lower_comparisons":sum(q["equal_count_swap_lower"] for q in records),
                "reverse_lower_pair_comparisons":sum(q["reverse_lower"] for q in records),
                "reverse_upper_pair_comparisons":sum(q["reverse_upper"] for q in records),
                "capacity_only_lower_pair_comparisons":sum(q["capacity_only_lower"] for q in records),
                "certificates":[{"alternative":q["alternative"],"pairs":q["pairs_lower"],
                                 "capacity_only_pairs":q["capacity_only_pairs_lower"]}
                                for q in records if q["reverse_lower"]]}
        results[label]=z
    return results

def process(r):
    site=str(r["selection"]["site"]);continent=r["selection"]["sample"]["continent"]
    result={"site":site,"continent":continent,"status":r["status"],"windows":{}}
    if r["status"]!="ok":return result
    lo,hi,tr,manifest=load(r["selection"])
    an=verify_anchor_and_input(r,r["selection"],lo,hi,tr,manifest)
    for k,w in sorted(r["windows"].items()):
        y,m=map(int,k.split("-"));start=(y-2022)*12+m-1
        result["windows"][k]=window(lo[start:start+6],hi[start:start+6],tr,an,w)
        print(f"GRID_WINDOW {site} {k} complete",flush=True)
    result["raster_hashes_verified"]=36
    return result

def run(folder,out):
    out.mkdir(parents=True,exist_ok=True)
    files=sorted(folder.glob("**/holdout_*.json"))
    files=[p for p in files if p.name!="holdout_summary.json"]
    if not files:raise ValueError("No archived site records")
    for p in files:
        r=read_json(p);site=str(r["selection"]["site"])
        try:z=process(r)
        except Exception as e:
            traceback.print_exc()
            z={"site":site,"continent":r["selection"]["sample"]["continent"],
               "status":"error","reason":str(e),"windows":{}}
        write_json(out/f"grid_{site}.json",z)
        print("GRID_SITE "+json.dumps({"site":site,"status":z["status"],"windows":len(z["windows"]),"reason":z.get("reason")}),flush=True)

def summarize(folder,out):
    rows=[read_json(p) for p in sorted(folder.glob("**/grid_*.json")) if p.name!="grid_summary.json"]
    if len(rows)!=126 or len({r["site"] for r in rows})!=126:raise ValueError("Missing or duplicated original IDs")
    ok=[r for r in rows if r["status"]=="ok"]
    W=[(r["site"],r["continent"],k,w) for r in ok for k,w in r["windows"].items()]
    complete=len(ok)==125 and len(W)==500 and sum(r["status"]=="insufficient_anchors" for r in rows)==1
    result={"scope":"post-holdout full-panel fixed-budget grid; not independent confirmation",
            "intended":126,"success":len(ok),"windows":len(W),"complete_original_panel":complete,
            "failures":[{"site":r["site"],"status":r["status"],"reason":r.get("reason")} for r in rows if r["status"]!="ok"],
            "grid":list(LABELS),"references":{}}
    for ref in ("all_23","block_1","matched"):
        # Eligibility is fixed across budgets; compare the same site/window set.
        ws=[(i,c,k,w) for i,c,k,w in W if ref in w["4.0"]]
        table={};all_lower=set();all_cap=set();at4=set()
        for label in LABELS:
            if any(ref not in w[label] for i,c,k,w in ws):raise ValueError("Eligibility changed with budget")
            q=[(i,c,k,w[label][ref]) for i,c,k,w in ws]
            def ids(key):return {i for i,c,k,v in q if v[key]>0}
            lower=ids("reverse_lower_comparisons");upper=ids("reverse_upper_comparisons")
            cap=ids("capacity_only_lower_comparisons");capupper=ids("capacity_only_upper_comparisons")
            all_lower.update(lower);all_cap.update(cap)
            if label=="4.0":at4=lower.copy()
            table[label]={"reverse_sites_lower":len(lower),"reverse_sites_upper":len(upper),
                "capacity_only_sites_lower":len(cap),"capacity_only_sites_upper":len(capupper),
                "reverse_windows_lower":sum(v["reverse_lower_comparisons"]>0 for i,c,k,v in q),
                "reverse_pair_comparisons_lower":sum(v["reverse_lower_pair_comparisons"] for i,c,k,v in q),
                "capacity_only_pair_comparisons_lower":sum(v["capacity_only_lower_pair_comparisons"] for i,c,k,v in q),
                "swap_sites_lower":len(ids("swap_lower_comparisons")),
                "equal_count_swap_sites_lower":len(ids("equal_count_swap_lower_comparisons")),
                "reverse_ids_lower":sorted(lower),"capacity_only_ids_lower":sorted(cap),
                "reverse_continents_lower":sorted({c for i,c,k,v in q if i in lower})}
        if complete and (table["4.0"]["reverse_sites_lower"],table["4.0"]["capacity_only_sites_lower"])!=EXPECTED_4[ref]:
            raise ValueError(f"Frozen 4 km result did not reproduce: {ref}")
        if table["0.0"]["reverse_sites_lower"] or table["unlimited"]["capacity_only_sites_lower"]:
            raise AssertionError("Zero or unlimited control failed")
        result["references"][ref]={"eligible_sites":len({i for i,c,k,w in ws}),"eligible_windows":len(ws),
            "eligible_comparisons":sum(w["4.0"][ref]["comparisons"] for i,c,k,w in ws),
            "any_budget_certified_sites":len(all_lower),"any_budget_capacity_only_sites":len(all_cap),
            "new_certified_sites_not_at_4km":len(all_lower-at4),
            "new_certified_ids_not_at_4km":sorted(all_lower-at4),"table":table}
    out.mkdir(parents=True,exist_ok=True)
    write_json(out/"grid_summary.json",result)
    print("GRID_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    z=np.zeros((3,3),bool);a=z.copy();b=z.copy();a[0,1]=True;b[1,0]=True;u=a|b
    x=metrics(a,a,b,b,u)
    assert x["reverse_lower"]==x["reverse_upper"]==x["capacity_only_lower"]==1
    assert x["equal_count_swap_lower"] and x["pairs_lower"]==[[0,1]]
    x=metrics(a,u,b,u,u)
    assert x["reverse_lower"]==0 and x["reverse_upper"]==1
    assert metrics(u,u,u,u,u)["reverse_lower"]==0
    assert metrics(a,a,b,b,z)["capacity_only_lower"]==0
    print("Capacity-grid reciprocal certificate tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=["test","run","summary"],required=True)
    p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="run":run(a.input,a.out)
    else:summarize(a.input,a.out)
