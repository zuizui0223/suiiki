"""Post-fit reporting only: distinguish incremental order value from baseline value.
No model changes, tuning, selection, or new significance tests.
"""
import argparse,json,math
from pathlib import Path
def audit(model,kind):
    if not model or "scores" not in model:return {"status":(model or {}).get("status","UNAVAILABLE")}
    if kind=="community":
        actual,base,inventory,reverse,metric,fold=("actual_order","baseline","inventory","reversed_order","reach_weighted_mse","fold_mse")
    else:
        actual,base,inventory,reverse,metric,fold=("actual_interaction","base","inventory_interaction","reversed_interaction","log_loss","fold_log_loss")
    scores=model["scores"]
    def compare(a,b):
        x,y=scores[a],scores[b]
        if set(x[fold])!=set(y[fold]) or y[metric]<=0:raise ValueError("Incompatible score receipt")
        d=x[metric]-y[metric]
        return {"delta":d,"improvement_pct":-100*d/y[metric],
                "folds_improved":sum(x[fold][k]<y[fold][k] for k in x[fold]),"folds":len(x[fold])}
    return {"status":model["status"],"original_order_both_gates":model["order_both_gates"],
            "actual_vs_inventory":compare(actual,inventory),"actual_vs_reversed":compare(actual,reverse),
            "actual_vs_baseline":compare(actual,base),
            "baseline_definition":"survey and environment controls without flow features" if kind=="community" else "original flow main effects and species/detection controls without added morphology block",
            "scope":"descriptive same-fold score audit; not an added confirmatory gate or statistical test"}
def panel(p):
    return {"community":{k:audit(v,"community") for k,v in p.get("community",{}).items() if isinstance(v,dict)},
            "morphology":{k:audit(v,"morphology") for k,v in p.get("morphology",{}).get("models",{}).items()},
            "status":p.get("status")}
def run(src,out):
    q=json.loads(src.read_text())
    result={"scope":"post-result interpretation of frozen prediction scores; not new model fitting",
            "coverage":q["new_reaches"],"pooled_coverage":q["pooled_coverage"],
            "primary":panel(q["primary_new_reaches"]),"secondary":panel(q["secondary_pooled_with_opened_west"]),
            "stages":{str(s["stage"]):panel(s) for s in q["stage_models"]}}
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("CONUS_BASELINE_AUDIT "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.input,a.out)
