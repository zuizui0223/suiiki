"""Resume model fit from saved graph endpoint tables; no recomputation."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from fish_habitat_amount import C,safe
from fish_mosaic_eval import evaluate
out=Path("endpoint_results");out.mkdir(exist_ok=True)
z=pd.read_csv("endpoint_input/full_endpoint.csv").rename(columns={"status_y":"endpoint_status","status_x":"status"})
e=pd.read_csv("endpoint_input/early_endpoint.csv").rename(columns={"status_y":"endpoint_status","status_x":"status"})
assert len(z)==541 and len(e)==365 and "endpoint_status" in z and "endpoint_status" in e
z.to_csv(out/"full_endpoint.csv",index=False);e.to_csv(out/"early_endpoint.csv",index=False)
print("ENDPOINT_SUPPORT "+json.dumps(safe({"full":z.endpoint_status.value_counts().to_dict(),"early":e.endpoint_status.value_counts().to_dict(),"co_wet_quantiles":z.endpoint_co_wet.quantile([0,.25,.5,.75,1]).to_dict() if "endpoint_co_wet" in z else {}})),flush=True)
if "endpoint_co_wet" not in z or "endpoint_co_wet" not in e:raise SystemExit()
for g in [z,e]:g["low_precip"]=-np.log1p(g.bio12)
# Controls match endpoint availability and static sample access, not comparisons against graph geometry alone.
B=[k for k in C if k!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6","wet3","recurrence","continuity","sample_static_access","sample_snap_stable","sample_snap_dynamic","endpoint_observed_share"]
T=["endpoint_co_wet"];P=[("endpoint_co_wet","dry6")]
spec={"base":[],"endpoint":T,"moderation":T+["endpoint_co_wet*dry6"]};contrasts=[("endpoint","base"),("moderation","endpoint"),("moderation","base")]
evaluate(z,e,B,T,P,spec,contrasts,out,"Sampled dynamic (<90% long-term occurrence) wet endpoint with observed co-wet stable (>=90%) endpoint within 20 km along undirected RiverATLAS graph. Only known endpoint status; not all intervening reaches wet. >=2 snap each category, >=50% snap, >=12 known wet-dynamic events, >=50% event ascertainment. Controls static sampled reachability.")
