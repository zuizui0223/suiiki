"""Species-level persistence and historical-pool reappearance; blocked out-of-sample tests."""
from pathlib import Path
import json,zipfile
from collections import defaultdict
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from rivfishtime_frame import readcsv,prepare
o=Path("migration_transfer");o.mkdir(exist_ok=True)
d=pd.read_csv("graph_mechanism/paired.csv",dtype={"series":str})
t=pd.read_parquet("fishbase_extension/species.parquet")
names={k.lower():k for k in t.columns};assert {"genus","species","anacat","migratref"}<=set(names)
t=t.rename(columns={names[k]:k for k in ["genus","species","anacat","migratref"]})
t["species_name"]=(t.genus.fillna("").astype(str).str.strip()+" "+t.species.fillna("").astype(str).str.strip()).str.lower()
t=t[t.anacat.isin(["non-migratory","potamodromous"])].copy()
ambig=t.groupby("species_name").anacat.nunique();t=t[~t.species_name.isin(ambig[ambig.gt(1)].index)]
t["migratory"]=t.anacat.eq("potamodromous").astype(int);t["referenced"]=pd.to_numeric(t.migratref,errors="coerce").gt(0)
t=t.groupby("species_name").agg(migratory=("migratory","first"),referenced=("referenced","max"))
p=Path("historical_frame/source")
with zipfile.ZipFile(p/"RivFishTIME_SurveyTable.csv.zip") as z:
    n=[k for k in z.namelist() if Path(k).name.lower()=="rivfishtime_surveytable.csv"];assert len(n)==1
    a,_=readcsv(z.read(n[0]))
b,_=readcsv((p/"RivFishTIME_TimeseriesTable.csv").read_bytes());md,ev,receipt=prepare(a,b)
hist=defaultdict(list)
for (ts,y,q),v in ev.items():hist[(ts,q)].append((y,v["unit"],v["species"]))
for h in hist.values():h.sort(key=lambda i:i[0])
rows=[];risk_counts=defaultdict(int)
for i,x in enumerate(d.itertuples(index=False)):
    a=ev[(x.series,x.year-1,x.quarter)];b=ev[(x.series,x.year,x.quarter)]
    p0,p1=a["species"],b["species"]
    assert a["unit"]==b["unit"] and len(p0)==x.n0 and len(p1)==x.n1 and len(p0-p1)==x.losses
    # Prior same-quarter observations only, before the outcome year, same unit.
    h=[(y,sp) for y,u,sp in hist[(x.series,x.quarter)] if y<=x.year-1 and u==a["unit"]]
    assert h and h[-1][0]==x.year-1
    earlier=[(y,sp) for y,sp in h if y<x.year-1]
    pool=set().union(*(sp for y,sp in earlier)) if earlier else set()
    for endpoint,risk in [("loss",p0),("reappear",pool-p0)]:
        for sp in sorted(risk):
            risk_counts[endpoint]+=1
            k=sp.lower()
            if k not in t.index:continue
            tr=t.loc[k];positive=[y for y,ss in h if sp in ss]
            assert positive
            r={"pair":i,"series":x.series,"year":x.year,"quarter":x.quarter,"species_name":k,"river_block":str(x.river_block),"source":str(x.source),"region":x.region,"endpoint":endpoint,"y":int(sp not in p1) if endpoint=="loss" else int(sp in p1),"migratory":int(tr.migratory),"referenced":bool(tr.referenced),"history_n":len(h),"history_freq":len(positive)/len(h),"years_since":x.year-1-max(positive),"log_n0":np.log1p(x.n0),"decline":-x.delta_actual_lower_4_reach_final,"decline_upper":-x.delta_actual_upper_4_reach_final,"reverse_decline":-x.delta_reverse_lower_4_reach_final,"wet_decline":-x.delta_wetmean,"static_decline":-x.delta_static_lower_component,"known_change":x.delta_known,"baseline_access":x.actual_lower_4_reach_final_0,"wet0":x.wetmean_0,"wetrange0":x.wetrange_0,"wetrange_change":x.delta_wetrange,"switch0":x.switch_0,"switch_change":x.delta_switch,"known0":x.known_0}
            rows.append(r)
v=pd.DataFrame(rows);assert not v.duplicated(["pair","endpoint","species_name"]).any()
v.to_csv(o/"risk_panel.csv",index=False)
coverage=[];results=[];assoc=[];predrows=[]
def ci(a):
    x=np.asarray(a)
    if len(x)<10:return [None,None]
    return np.quantile(np.random.default_rng(791).choice(x,size=(2000,len(x)),replace=True).mean(1),[.025,.975]).tolist()
def residualize(X,g1,g2):
    q=X.copy().astype(float)
    for _ in range(2000):
        old=q.copy();q-=q.groupby(g1).transform("mean");q-=q.groupby(g2).transform("mean")
        if np.max(np.abs((q-old).to_numpy()))<1e-10:return q
    raise RuntimeError("Residualization failed")
for endpoint in ["loss","reappear"]:
    for scope,zz in [("all",v[v.endpoint.eq(endpoint)]),("referenced",v[v.endpoint.eq(endpoint)&v.referenced])]:
        z=zz.dropna().copy().reset_index(drop=True)
        for k in (2,3,4):z[f"season_{k}"]=(z.quarter==k).astype(float)
        c={"endpoint":endpoint,"scope":scope,"rows":len(z),"events":int(z.y.sum()),"pairs":int(z.pair.nunique()),"species":int(z.species_name.nunique()),"blocks":int(z.river_block.nunique()),"regions":z.region.value_counts().to_dict()}
        coverage.append(c)
        # Identical species and survey pairs for every explanatory alternative.
        for region,raw in [("ALL",z)]+list(z.groupby("region")):
            q=raw[raw.groupby("pair").migratory.transform("nunique").ge(2)].reset_index(drop=True)
            for exposure in ["decline","decline_upper","reverse_decline"]:
                rec={"endpoint":endpoint,"scope":scope,"region":region,"exposure":exposure,"n":len(q),"pairs":int(q.pair.nunique()),"blocks":int(q.river_block.nunique()),"species":int(q.species_name.nunique())}
                if len(q)<100 or q.river_block.nunique()<10 or q.species_name.nunique()<10 or q.y.nunique()<2:
                    assoc.append({**rec,"status":"INSUFFICIENT"});continue
                cols=[exposure,"wet_decline","static_decline","known_change","baseline_access"]
                X=pd.DataFrame({k:q.migratory*(q[k]-q[k].mean())/max(q[k].std(),1e-12) for k in cols})
                # History frequency and recency vary within survey pairs for each species.
                history=["history_freq"] if endpoint=="loss" else ["history_freq","years_since"]
                for k in history:X[k]=q[k]
                X["y"]=q.y;u=residualize(X,q.pair,q.species_name);xx=u.drop(columns="y");yy=u.y
                xx=xx.loc[:,xx.std()>1e-10]
                if exposure not in xx or np.linalg.matrix_rank(xx.to_numpy())<xx.shape[1]:
                    assoc.append({**rec,"status":"COLLINEAR"});continue
                grp=np.column_stack([pd.factorize(q.river_block)[0],pd.factorize(q.species_name)[0]])
                f=sm.OLS(yy,xx).fit(cov_type="cluster",cov_kwds={"groups":grp,"use_correction":True})
                interval=f.conf_int().loc[exposure].tolist();assoc.append({**rec,"status":"FIT","beta":float(f.params[exposure]),"ci95":[float(x) if np.isfinite(x) else None for x in interval]})
        if len(z)<100 or z.y.nunique()<2:continue
        base=["migratory","year","season_2","season_3","season_4","history_n","history_freq","years_since","log_n0","wet_decline","wet0","wetrange0","wetrange_change","switch0","switch_change","known0","known_change","static_decline"]
        interactions=["wet_decline","static_decline","known_change","baseline_access"]
        for k in interactions+["decline","decline_upper","reverse_decline"]:z["M_"+k]=z.migratory*z[k]
        base=base+[f"M_{k}" for k in interactions if k!="baseline_access"]
        access=base+["decline","baseline_access","M_baseline_access"]
        models={"baseline":base,"access":access,"trait_access":access+["M_decline"],"trait_upper":base+["decline_upper","baseline_access","M_baseline_access","M_decline_upper"],"trait_reverse":base+["reverse_decline","baseline_access","M_baseline_access","M_reverse_decline"]}
        cols=list(dict.fromkeys(k for m in models.values() for k in m))
        z=z[np.isfinite(z[cols+["y"]]).all(axis=1)].sort_values(["pair","species_name"]).reset_index(drop=True);y=z.y.to_numpy()
        pairs=[("access","baseline"),("trait_access","access"),("trait_access","baseline"),("trait_access","trait_reverse"),("trait_access","trait_upper")]
        def fit(tr,te):
            return {m:make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=1000)).fit(z.iloc[tr][cs],y[tr]).predict_proba(z.iloc[te][cs])[:,1] for m,cs in models.items()}
        def score(ix,pr,split,region,block):
            e=pd.DataFrame({m:(y[ix]-p)**2 for m,p in pr.items()});g=z.iloc[ix][block].astype(str).reset_index(drop=True);by=e.groupby(g).mean()
            for m,b in pairs:
                a=by[b]-by[m];results.append({"endpoint":endpoint,"scope":scope,"split":split,"region":region,"n":len(ix),"blocks":len(a),"candidate":m,"reference":b,"brier_gain":float(a.mean()),"ci95":ci(a),"brier":float(e[m].mean()),"baseline_brier":float(e[b].mean())})
        for block in ["river_block","source","species_name"]:
            if z[block].nunique()<5:continue
            pp={m:np.full(len(z),np.nan) for m in models};ok=True
            for tr,te in GroupKFold(5).split(z,y,z[block]):
                assert not set(z.iloc[tr][block])&set(z.iloc[te][block])
                if len(np.unique(y[tr]))<2:ok=False;break
                for m,p in fit(tr,te).items():pp[m][te]=p
            if ok:score(np.arange(len(z)),pp,block,"ALL",block)
        for region in sorted(z.region.unique()):
            test=z.region.eq(region);train=~test&~z.river_block.isin(z.loc[test,"river_block"])&~z.source.isin(z.loc[test,"source"])
            tr=np.flatnonzero(train);te=np.flatnonzero(test)
            if len(tr)<100 or len(te)<20 or len(np.unique(y[tr]))<2:continue
            score(te,fit(tr,te),"realm",region,"river_block")
summary={"risk_records_before_trait_match":dict(risk_counts),"coverage":coverage,"association":assoc,"predictions":results,"interpretation":"Reappearance risk restricted to species observed at this station in an earlier same-quarter survey with same abundance unit and absent last year. No future species pool. Loss/non-detection is not death, reappearance is not proven recolonization. Negative decline interaction for loss is relative resistance; negative for reappearance means stronger advantage when access increases."}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("MIGRATION_TRANSFER "+json.dumps({"risk":dict(risk_counts),"coverage":coverage,"association":[x for x in assoc if x["exposure"]=="decline" and x["region"] in ["ALL","Nearctic","Palearctic"]],"predictions":[x for x in results if x["scope"]=="all" and x["candidate"]=="trait_access" and x["reference"]=="access"]},allow_nan=False),flush=True)
