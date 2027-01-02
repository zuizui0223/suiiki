"""Paired uncertainty and sampling-precision audit on completed run 53226471345.

No new retrieval, fits or support choices using outcome direction. All exposure
definitions, basin membership and standardization are from the frozen reducer.
Direct coefficient contrasts use joint block-sandwich influence functions instead
of treating coefficients on the same fish assemblages as independent estimates.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import t
from fish_water_remeasurement_frame import panel, checked_csv
from fish_water_remeasurement_reduce import WATER, B,T,S,I,Y,CONTRASTS,FOCAL

METRIC_SHA="62b020f539dd0d62ff5d181a427da5fbd1c5e8182cf9467fc0ccb63014afcc02"
FOCAL_SHA="f1853ac750b75d328b3688810c8f680e5036e701c74a6114eac24feed74c9376"
LEDGER_SHA="4bbb24b59a09d54f178a1f2b5b2d2b20dd9a3bcb718816681182149099122559"
KEYS=["wet3_excess","dry6_excess","continuity","calendar_excess"]
PERIODS=["2019-21","2022-24"]
GROUPS=[f"fresh24_{i:02}" for i in range(1,11)]

def holm(p):
    p=np.asarray(p);i=np.argsort(p);a=np.empty_like(p);a[i]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[i]));return a

def calc(g,ref,blocks,model):
    cols=B+T+S
    inter=I if model=="M3i_interaction" else []
    mu=ref[cols].mean();sd=ref[cols].std(ddof=0).replace(0,1)
    X=(g[cols]-mu)/sd;A=(ref[cols]-mu)/sd
    for a,b in inter:
        z=A[a]*A[b];X[a+"*"+b]=(X[a]*X[b]-z.mean())/(z.std(ddof=0) or 1)
    X=X.loc[:,X.std()>1e-10]
    X=pd.concat([pd.Series(1.,index=X.index,name="const"),X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
    xx=X.to_numpy();n,k=xx.shape;G=len(blocks)
    assert n>k+8 and G>=10 and np.linalg.matrix_rank(xx)==k
    yy=(g[Y]-ref[Y].mean())/ref[Y].std(ddof=0).replace(0,1)
    for name,(a,b) in CONTRASTS.items():yy[name]=yy[a]-yy[b]
    inv=np.linalg.inv(xx.T@xx)
    adjust=np.sqrt(G/(G-1)*(n-1)/(n-k))
    out={}
    for (mod,outcome,term),direction in FOCAL.items():
        if mod!=model:continue
        y=yy[outcome].to_numpy();beta=np.linalg.lstsq(xx,y,rcond=None)[0]
        residual=y-xx@beta
        scores=np.array([(inv@xx[g.block.eq(b)].T@residual[g.block.eq(b)])[X.columns.get_loc(term)] for b in blocks])*adjust
        val=beta[X.columns.get_loc(term)];se=np.sqrt(scores@scores);half=t.ppf(.975,G-1)*se
        out[(model,outcome,term)]=(float(val),scores,float(val-half),float(val+half),direction)
    return out

def main():
    d,e=panel();ref=d[d.basin.isin(e.basin)]
    m=checked_csv("remeasure_results/basin_descriptor_support.csv",METRIC_SHA)
    f=checked_csv("remeasure_results/focal_effects.csv",FOCAL_SHA)
    l=checked_csv("remeasure_results/source_ledger.csv",LEDGER_SHA)
    assert len(m)==361*14*2 and not m.duplicated(["basin","condition","period"]).any()
    assert len(l)==91*73 and l.status.eq("OK").sum()==6552 and l.status.eq("SELECTED").sum()==91
    ds={}
    for (condition,period),q in m[m.status.eq("OK")].groupby(["condition","period"]):
        ds[condition,period]=d.drop(columns=WATER).merge(q[["basin"]+WATER],on="basin",validate="one_to_one")
    cases=[
        ("original24_replay","all361",{"archived":d,"original24_2022-24":ds["original24","2022-24"]},[("archived","original24_2022-24")]),
        ("fresh240_cross_period","paired_periods",{"archived":d,"fresh240_2019-21":ds["fresh240","2019-21"],"fresh240_2022-24":ds["fresh240","2022-24"]},[("archived","fresh240_2019-21"),("archived","fresh240_2022-24"),("fresh240_2022-24","fresh240_2019-21")]),
        ("common_draw_density","common_intensity",{"archived":d,**{f"{c}_{p}":ds[c,p] for c in ["fresh24_01","fresh96_01","fresh240"] for p in PERIODS}},
         [(f"fresh24_01_{p}",f"fresh96_01_{p}") for p in PERIODS]+[(f"fresh96_01_{p}",f"fresh240_{p}") for p in PERIODS]),
    ]
    outputs=[]
    for case,cohort,its,pairs in cases:
        common=set.intersection(*[set(g.basin) for g in its.values()])
        expected={"all361":361,"paired_periods":260,"common_intensity":224}[cohort];assert len(common)==expected
        vals={}
        for name,g in its.items():
            g=g[g.basin.isin(common)].sort_values("basin").reset_index(drop=True)
            blocks=sorted(g.block.unique());G=len(blocks)
            vals[name]={}
            for model in ["M3_isolation","M3i_interaction"]:vals[name].update(calc(g,ref,blocks,model))
            if case=="original24_replay" and name!="archived":
                fc,fp,fg="original24","2022-24","period_available"
            elif name=="archived":
                fc,fp,fg=("archived","2022-24","all361") if case=="original24_replay" else ("fresh240","archived",cohort) if cohort=="paired_periods" else ("common","archived",cohort)
            else:fc,fp=name.rsplit("_",1);fg=cohort
            src=f[(f.condition==fc)&(f.period==fp)&(f.cohort==fg)&(f.scale=="frozen")]
            for (model,y,term),(beta,scores,lo,hi,direction) in vals[name].items():
                r=src[(src.model==model)&(src.outcome==y)&(src.term==term)]
                assert len(r)==1 and np.max(np.abs(r[["beta","lo","hi"]].to_numpy()[0]-[beta,lo,hi]))<1e-8,(case,name,y,term)
        for a,b in pairs:
            for (model,y,term),(va,sa,la,ha,sign) in vals[a].items():
                vb,sb,lb,hb,_=vals[b][model,y,term]
                delta=vb-va;se=np.linalg.norm(sb-sa);crit=t.ppf(.975,G-1)
                p=2*t.sf(abs(delta/se),G-1) if se else float(delta==0)
                outputs.append(dict(case=case,comparison_a=a,comparison_b=b,n=len(common),blocks=G,model=model,outcome=y,term=term,
                                    beta_a=va,beta_b=vb,delta=delta,delta_lo=delta-crit*se,delta_hi=delta+crit*se,p=p,same_direction=bool(va*sign>0 and vb*sign>0)))
    delta=pd.DataFrame(outputs)
    delta["holm_p"]=delta.groupby(["case","comparison_a","comparison_b"]).p.transform(holm)
    # Disjoint 24 vs 24 and 96 vs 96, same basin sets; all-10 pairwise sensitivity.
    repeat=[]
    for per in PERIODS:
        q=m[m.period.eq(per)&m.status.eq("OK")].pivot(index="basin",columns="condition",values=KEYS)
        for term in KEYS:
            for mode,gs in [("first2",GROUPS[:2]),("all10",GROUPS)]:
                x=q[term].dropna(subset=gs+["fresh96_01","fresh96_02"])
                a=x[gs].to_numpy();i,j=np.triu_indices(len(gs),1)
                r24=float(np.sqrt(np.mean((a[:,i]-a[:,j])**2)))
                r96=float(np.sqrt(np.mean((x.fresh96_01-x.fresh96_02)**2)))
                repeat.append(dict(period=per,term=term,mode=mode,n=len(x),rmse24=r24,rmse96=r96,relative_reduction=1-r96/r24))
    o=Path("paired_precision_results");o.mkdir(exist_ok=True)
    delta.to_csv(o/"paired_coefficient_differences.csv",index=False)
    pd.DataFrame(repeat).to_csv(o/"sampling_repeatability.csv",index=False)
    s={"primary_240_paired_n":260,"equal_intensity_n":224,"all_tile_month_files":6552,"valid_states":int(l[l.status.eq("OK")]["observed"].sum()),
       "scope":"paired model coefficient contrasts with shared fish faunas and matched geography, not independent biology; no equivalence claim from nonsignificance"}
    (o/"summary.json").write_text(json.dumps(s,indent=2)+"\n")
    print("PAIRED_PRECISION",json.dumps(s),flush=True)
    print(delta.to_string(index=False,float_format=lambda x:f"{x:.4f}"))
    print(pd.DataFrame(repeat).to_string(index=False,float_format=lambda x:f"{x:.4f}"))

if __name__=="__main__": main()
