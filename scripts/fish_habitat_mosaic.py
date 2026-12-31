"""Observed pixel composition and pairwise asynchrony; no missing-state imputation."""
from pathlib import Path
import numpy as np,pandas as pd
from fish_habitat_amount import C
from fish_mosaic_eval import evaluate
files=list(Path("chronology_shards").glob("**/monthly.csv"));assert len(files)==24
keep={0,1,2,3,4,5,6,7,8,9,10,11,12,15,17,19}
months=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
def read_paths(fs):return pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
def qualified(g):
    for h in [2,3,6]:g=g[(g[f"dry{h}_n"]>=12)&(g[f"wet{h}_n"]>=12)&(g[f"dry{h}_draws"]>=3)&(g[f"wet{h}_draws"]>=3)]
    return g.copy()
def derive(g,fs):
    s=read_paths(fs);sel=read_paths([p.parent/"selected.csv" for p in fs]);assert not s.duplicated(["basin","draw","month"]).any() and not sel.duplicated(["basin","draw"]).any()
    s=s[s.basin.isin(g.basin)].copy();s["wet"]=s.state.map({1:0.,2:1.})
    a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months)
    loc=sel.set_index(["basin","draw"])[["lon","lat"]];rows=[]
    for basin,h in a.groupby(level=0):
        v=h.to_numpy();q=np.isfinite(v).sum(1)>=12;v=v[q];ll=loc.loc[h.index].to_numpy()[q];assert len(v)>=12
        rate=np.nanmean(v,axis=1);stable=rate>=.9;dynamic=(rate>.1)&(rate<.9)
        vals=[];opp=[];pairs=0
        for i in range(len(v)):
            for j in range(i+1,len(v)):
                if np.array_equal(ll[i],ll[j]):continue
                ok=np.isfinite(v[i])&np.isfinite(v[j])
                if ok.sum()<12:continue
                x,y=v[i,ok],v[j,ok]
                if x.std()==0 or y.std()==0:continue
                vals.append(float(np.corrcoef(x,y)[0,1]));opp.append(float(np.mean(x!=y)));pairs+=1
        rows.append({"basin":basin,"stable_recent":float(stable.mean()),"dynamic_recent":float(dynamic.mean()),"asynchrony":1-float(np.mean(vals)) if pairs>=3 else np.nan,"opposite_state":float(np.mean(opp)) if pairs>=3 else np.nan,"async_pairs":pairs,"composition_draws":len(v)})
    return g.merge(pd.DataFrame(rows),on="basin",validate="one_to_one")
z=qualified(pd.read_csv("spell_input/full_spell_panel.csv"));e=qualified(pd.read_csv("spell_input/early_spell_panel.csv"));assert len(z)==541 and len(e)==365
z=derive(z,files);e=derive(e,[p for p in files if int(p.parent.name.rsplit("-",1)[1]) in keep])
for g in [z,e]:g["low_precip"]=-np.log1p(g.bio12)
out=Path("mosaic_results");out.mkdir(exist_ok=True);z.to_csv(out/"full_mosaic.csv",index=False);e.to_csv(out/"early_mosaic.csv",index=False)
B=[k for k in C if k!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6","wet3","recurrence","continuity"]
T=["stable_recent","dynamic_recent","asynchrony"];P=[("stable_recent","dynamic_recent"),("asynchrony","graph_far20")]
spec={"base":[],"composition":T[:2],"async":[T[2]],"additive":T,"coexist":T+["stable_recent*dynamic_recent"],"both":T+["stable_recent*dynamic_recent","asynchrony*graph_far20"]}
contrasts=[("composition","base"),("async","base"),("additive","base"),("coexist","additive"),("coexist","base"),("both","coexist")]
evaluate(z,e,B,T,P,spec,contrasts,out,"2022-2024 sample stable >=90% wet, variable 10-90% wet; pairwise asynchrony = 1 - mean phi across distinct native pixels with >=12 jointly observed months and nonconstant states; at least 3 paired estimates. Controls include 6-month dry, 3-month wet, lag1/12, mean amount and wet prevalence. Fixed 541 target.")
