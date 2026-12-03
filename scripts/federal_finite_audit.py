"""Cross-check finite CPUE for all frozen western intervals and repeat-site coverage."""
import argparse,json,math,hashlib
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from federal_fish_flow import pairs,obtain_fish,rank,open_flow,NAME,write
SHA="6446bdb85b44d85f0882abe356f014db6c43adbe3e158175c69e1098d367c8d8"
def run(fish,source,out):
    df,receipt=obtain_fish(fish)
    if receipt["csv_sha256"]!=SHA:raise ValueError("Frozen source mismatch")
    old=json.loads((source/"candidate_frame.json").read_text())
    if len(old)!=86:raise ValueError("Frozen western frame mismatch")
    taxa=[k for k in df if NAME.fullmatch(k)]
    a=df[taxa].apply(pd.to_numeric,errors="coerce")
    nonfinite=~np.isfinite(a.to_numpy(float)).all(axis=1)
    # Recompute full candidate pair rules after removing nonfinite rows.
    # This is an explicit data-quality correction, not outcome-based.
    clean=df.loc[~nonfinite].reset_index(drop=True)
    ds,ids,flow=open_flow()
    try:
        original,frame=pairs(df,ids)
        fresh,new=pairs(clean,ids)
    finally:ds.close()
    if {rank(r):r for r in old}!={rank(r):r for r in original}:raise ValueError("Frozen pair reconstruction mismatch")
    previous={rank(r):r for r in old};current={rank(r):r for r in fresh}
    shared=set(previous)&set(current)
    if any(previous[k]!=current[k] for k in shared):raise ValueError("Shared finite pairs changed")
    out.mkdir(parents=True,exist_ok=True)
    write(out/"finite_candidate_frame.json",fresh)
    result={"matrix_nonfinite_rows":int(nonfinite.sum()),
            "matrix_inf_rows":int(np.isinf(a.to_numpy(float)).any(axis=1).sum()),
            "matrix_nan_rows":int(np.isnan(a.to_numpy(float)).any(axis=1).sum()),
            "nonfinite_by_agency":dict(Counter(str(x) for x in df.loc[nonfinite,"Agency"])),
            "previous_western_intervals":len(old),"finite_western_intervals":len(fresh),
            "unchanged_intervals":len(shared),"removed_intervals":len(set(previous)-set(current)),
            "new_intervals_after_recomputing_adjacent_surveys":len(set(current)-set(previous)),
            "finite_frame":new,"same_frame":previous==current,
            "scope":"technical finite-value correction; no biological result"}
    write(out/"federal_finite_audit.json",result)
    print("FEDERAL_FINITE_AUDIT "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--fish",type=Path);p.add_argument("--source",type=Path);p.add_argument("--out",type=Path);a=p.parse_args();run(a.fish,a.source,a.out)
