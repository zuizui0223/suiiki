"""Coverage-aware pooled within-draw lag estimator; outcome-blind gates."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from fish_habitat_amount import load_panel,complete,safe,C,Y
o=Path("chronology_results");o.mkdir(exist_ok=True)
p=pd.read_csv("chronology_frame/draws.csv")
s=pd.concat([pd.read_csv(f) for f in Path("chronology_shards").glob("**/monthly.csv")],ignore_index=True)
assert not s.duplicated(["basin","draw","month"]).any() and s.state.isin([0,1,2,255]).all()
assert set(zip(s.basin,s.draw))<=set(zip(p.basin,p.draw))
s["wet"]=s.state.map({1:0.,2:1.})
months=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months)
def pooled(v,k):
    x,y=v[:,:-k],v[:,k:];ok=np.isfinite(x)&np.isfinite(y);n=ok.sum(1)
    x=np.where(ok,x,0);y=np.where(ok,y,0)
    q=n>=4
    xx=(x*x).sum(1)-x.sum(1)**2/np.maximum(n,1)
    yy=(y*y).sum(1)-y.sum(1)**2/np.maximum(n,1)
    xy=(x*y).sum(1)-x.sum(1)*y.sum(1)/np.maximum(n,1)
    q=q&(xx>1e-10)&(yy>1e-10)
    return (float(xy[q].sum()/np.sqrt(xx[q].sum()*yy[q].sum())) if q.sum()>=6 and n[q].sum()>=36 else np.nan,int(q.sum()),int(n[q].sum()))
rows=[];allcounts={}
for basin,g in a.groupby(level=0):
    v=g.to_numpy();n=np.isfinite(v).sum(1);v=v[n>=12]
    if len(v)<12:allcounts["draw"]=allcounts.get("draw",0)+1;continue
    # Permit missing actual months; require all 12 calendar months represented in >=2 distinct years.
    mask=np.isfinite(v).reshape(len(v),3,12);count=mask.sum(0)
    if (count>=3).sum()<24 or ((count>=3).sum(0)<2).any():allcounts["calendar"]=allcounts.get("calendar",0)+1;continue
    rates=np.nanmean(v,axis=1)
    # Equal weight to calendar months, then equal weight to supported years within each.
    values=v.reshape(len(v),3,12);num=np.nansum(values,axis=0)
    means=np.divide(num,count,out=np.full_like(num,np.nan,dtype=float),where=count>=3)
    avg=float(np.nanmean(np.nanmean(means,axis=0)))
    l1,n1,p1=pooled(v,1);l12,n12,p12=pooled(v,12)
    if not np.isfinite(l1+l12):allcounts["pairs"]=allcounts.get("pairs",0)+1;continue
    rows.append(dict(basin=basin,mean_fraction=avg,recurrence_direct=l12,continuity=l1,within_pixel_variance=float(np.mean(rates*(1-rates))),variable_draw_share=float(np.mean((rates>0)&(rates<1))),qualified_draws=len(v),pairs1=p1,pairs12=p12,pair_draws1=n1,pair_draws12=n12,observed_fraction=float(np.isfinite(v).mean()),observed_extent=float(np.mean(rates>0)),observed_persistent=float(np.mean(rates>=.9))))
m=pd.DataFrame(rows);m.to_csv(o/"pooled_metrics.csv",index=False)
r={"target":int(p.basin.nunique()),"records":len(s),"observed":int(s.wet.notna().sum()),"qualified":len(m),"exclusions":allcounts,"scope":"Observed pair pooled centered covariance; no imputation; >=12 draws with >=12 months, >=24 supported actual months, each calendar month >=2 supported years; >=6 variable draws and >=36 pairs per lag. Mean equal calendar month weights. Three-amount sensitivity uses long-term extent/persistent instead of short-window estimates."}
if len(m):
    z=load_panel().merge(m,on="basin",validate="one_to_one")
    z["long_mean_amount"]=z.mean_amount;z["mean_amount"]=z.extent+np.log(z.mean_fraction.where(z.mean_fraction>0));z["recurrence"]=z.recurrence_direct
    z=complete(z,[Y]+C+["mean_amount","extent","persistent_amount","recurrence","continuity","graph_far20","straight_far20","within_pixel_variance","variable_draw_share"])
    z.to_csv(o/"pooled_common_panel.csv",index=False)
    r.update(common_basins=len(z),regions=z.region.value_counts().to_dict(),blocks=int(z.block.nunique()),coverage_quantiles=z.observed_fraction.quantile([0,.25,.5,.75,1]).to_dict())
(o/"pooled_summary.json").write_text(json.dumps(safe(r),indent=2));print("POOLED_PANEL "+json.dumps(safe(r)),flush=True)
