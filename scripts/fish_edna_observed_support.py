"""Observation-aware chronology: preserve fixed pixels and annual marginals.
No imputation, no missing-to-dry conversion. Target-specific support is identical
for taxonomic and morphological endpoints; joint chronology is a sensitivity.
"""
from pathlib import Path
import argparse,json,math
import numpy as np,pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from fish_edna_order_validation import NMONTH,SIDE,FILL,window_probability,dump,BASE_COLS
from fish_edna_fdis_validation import get_design as old_design
OUT=Path("edna_observed_results")
FEATURES=["dry6_excess","wet3_excess","continuity","calendar_excess"]
FOCAL={"dry6_excess":"locomotion","wet3_excess":"all","continuity":"locomotion"}
BASE_M=["mean_amount","wet_fraction","variable_fraction","annual_variance","coverage","pixel_share","obs_sin","obs_cos"]
CONDITIONS={"observed12":(12,.30),"observed18":(18,.50)}
def obs_metrics(raw,mm,minmonths,minshare):
    assert raw.shape==(NMONTH,SIDE*SIDE)
    valid=raw!=FILL
    y=np.array([m[:4] for m in mm]);ys=np.unique(y)
    n0=np.array([valid[y==k].sum(0) for k in ys])
    keep=(valid.sum(0)>=minmonths)&((n0>=3).sum(0)>=2)
    z={"coverage":float(valid.mean()),"pixel_share":float(keep.mean()),"n_pixels":int(keep.sum()),
       "n_observed_months":int((valid.any(axis=1)).sum()),"status":"LOW_AMOUNT_SUPPORT"}
    if keep.mean()<minshare:return z
    a=raw[:,keep];v=a!=FILL;wet=(a>=50)&v
    rates=wet.sum(0)/v.sum(0)
    # No unobserved pixel-month is included in any denominator.
    # Amount on the same retained physical pixels, including never-water cells.
    m=np.array([int(x[-2:]) for x in mm]);w=v.sum(1);den=w.sum()
    z.update(status="AMOUNT_OK",mean_amount=float(np.where(v,a,0).sum()/den/100),
       wet_fraction=float(wet.sum()/den),variable_fraction=float(((rates>0)&(rates<1)).mean()),
       obs_sin=float(np.sum(w*np.sin(2*np.pi*m/12))/den),obs_cos=float(np.sum(w*np.cos(2*np.pi*m/12))/den))
    variable=(rates>0)&(rates<1);z["variable_pixels"]=int(variable.sum())
    if variable.sum()<3:return z
    v=v[:,variable];b=wet[:,variable];nv=v.shape[1]
    n={k:v[y==k].sum(0) for k in ys};wetn={k:b[y==k].sum(0) for k in ys}
    ps=np.array([np.divide(wetn[k],n[k],out=np.full(nv,np.nan),where=n[k]>0) for k in ys])
    z["annual_variance"]=float(np.nanmean(np.nanvar(ps,axis=0)))
    for state,h,label,minstarts in [(0,6,"dry6",2),(1,3,"wet3",3)]:
        ks={k:wetn[k] if state else n[k]-wetn[k] for k in ys}
        on=od=en=ed=0.;complete_total=0;starts=0;pix=np.zeros(nv,bool)
        for i in range(NMONTH-h+1):
            ok=v[i:i+h].all(0)
            if not ok.any():continue
            complete_total+=ok.sum();starts+=int(ok.sum()>=3);pix|=ok
            yy,cnt=np.unique(y[i:i+h],return_counts=True)
            od+=np.sum(ok&(b[i]==state));on+=np.sum(ok&(b[i:i+h]==state).all(0))
            ed+=np.sum(ok*window_probability(ks[y[i]],n[y[i]],1))
            pr=np.ones(nv)
            for k,c in zip(yy,cnt):pr*=window_probability(ks[k],n[k],int(c))
            en+=np.sum(ok*pr)
        z[label+"_support"]=float(complete_total/((NMONTH-h+1)*nv))
        z[label+"_starts"]=int(starts);z[label+"_pixels"]=int(pix.sum());z[label+"_observed_den"]=int(od)
        if od>=12 and ed>0 and starts>=minstarts and pix.sum()>=3:
            z[label+"_null"]=float(en/ed);z[label+"_excess"]=float(on/od-en/ed)
    ok=v[1:]&v[:-1];n_pair=ok.sum(0);x=b[:-1];w=b[1:]
    ux=np.divide((x*ok).sum(0),n_pair,out=np.zeros(nv),where=n_pair>0)
    uy=np.divide((w*ok).sum(0),n_pair,out=np.zeros(nv),where=n_pair>0)
    cross=np.divide((x*w*ok).sum(0),n_pair,out=np.zeros(nv),where=n_pair>0)-ux*uy
    d=np.sqrt(ux*(1-ux)*uy*(1-uy))
    eligible=(n_pair>=6)&(d>1e-10)
    z["continuity_support"]=float(ok.sum()/((NMONTH-1)*nv))
    z["continuity_pixels"]=int(eligible.sum())
    if eligible.sum()>=3:
        z["continuity"]=float((cross[eligible]/d[eligible]).mean())
        # Pooled lag-one used in previous eDNA run; not the primary same-pixel index.
        xx=x[ok];ww=w[ok]
        if xx.std()>0 and ww.std()>0:z["continuity_pooled"]=float(np.corrcoef(xx,ww)[0,1])
    obs=exp=dem=0.;nposs=0;pix=np.zeros(nv,bool);starts=0
    for lag in (12,24):
        for i in range(NMONTH-lag):
            j=i+lag;ok=v[i]&v[j];p=ps[np.where(ys==y[i])[0][0]];q=ps[np.where(ys==y[j])[0][0]]
            nposs+=nv;starts+=int(ok.sum()>=3);pix|=ok
            obs+=np.sum(ok&(b[i]==b[j]));exp+=np.sum(np.where(ok,p*q+(1-p)*(1-q),0));dem+=ok.sum()
    z["calendar_support"]=float(dem/nposs)
    if starts>=6 and pix.sum()>=3 and dem>=12:z["calendar_excess"]=float((obs-exp)/dem)
    return z

def read_input(sharddir):
    p=Path(sharddir);paths=sorted(p.glob("**/*.npz"));ledgers=sorted(p.glob("**/ledger.json"))
    ledger=[x for l in ledgers for x in json.loads(l.read_text())]
    assert len(ledgers)==24 and len(paths)==1845 and len(ledger)==1845
    assert all(x["status"]=="OK" for x in ledger)
    req=pd.read_csv("edna_frame/requests.csv",dtype={"point":str,"month":str})
    assert len(req)==56333
    lookup={}
    for p in paths:
        month=p.stem[-7:]
        with np.load(p,allow_pickle=False) as f:
            for pt,v in zip(f["point"],f["values"]):
                k=(str(pt),month)
                assert k not in lookup
                lookup[k]=v
    expected=set(zip(req.point,req.month))
    assert set(lookup)==expected,(len(lookup),len(expected))
    return lookup

def exposures(sharddir):
    OUT.mkdir(exist_ok=True)
    lookup=read_input(sharddir)
    windows=pd.read_csv("edna_frame/sample_windows.csv",dtype=str)
    frame=pd.read_csv("edna_frame/samples.csv",low_memory=False)
    assert windows.series.is_unique and frame.series.is_unique
    missing=np.full(SIDE*SIDE,FILL,np.uint8)
    res=[]
    for w in windows.itertuples():
        mm=w.months.split(";")
        raw=np.stack([lookup.get((w.point,m),missing) for m in mm])
        for setting,(mn,share) in CONDITIONS.items():
            res.append({"series":w.series,"observation_setting":setting,**obs_metrics(raw,mm,mn,share)})
    p=pd.DataFrame(res)
    for c in FEATURES+BASE_M+["dry6_null","wet3_null","dry6_support","wet3_support","continuity_support","calendar_support"]:
        if c not in p:p[c]=np.nan
    p.to_csv(OUT/"water_metrics.csv",index=False)
    q=frame.merge(p,on="series",validate="one_to_many")
    q.to_csv(OUT/"water_input.csv",index=False)
    supp=[]
    for setting,g in q.groupby("observation_setting"):
        for term in FEATURES+["joint"]:
            h=g.dropna(subset=FEATURES if term=="joint" else [term])
            supp.append({"observation_setting":setting,"term":term,"records":len(h),"sites":h.site.nunique(),"rivers":h.RivID.nunique()})
    dump(OUT/"water_support.json",{"files":1845,"shards":24,"point_months":len(lookup),"support":supp})
    print("OBSERVED_WATER_SUPPORT "+json.dumps(supp),flush=True)

def preprocess(d):
    for k in ["catch_area","discharge","bio01","bio12","HFP2009","env_volume","TotVolume"]:
        d[k]=pd.to_numeric(d[k],errors="coerce")
    for a,b in [("log_catch_area","catch_area"),("log_discharge","discharge"),("log_precip","bio12")]:
        d[a]=np.log1p(d[b].where(d[b]>=0))
    vol=d.TotVolume.where(d.TotVolume>0,d.env_volume.where(d.env_volume>0))
    d["volume_missing"]=vol.isna().astype(int)
    d["log_volume"]=np.log1p(vol.fillna(vol.median() if vol.notna().any() else 0))
    d["year"]=d.Year.astype(float);d["sinmonth"]=np.sin(2*np.pi*d.Month/12);d["cosmonth"]=np.cos(2*np.pi*d.Month/12)
    d["method"]=d.DataID.astype(str)+"|"+d.Primer.fillna("unknown").astype(str)
    return d

def design(g,cols,focal):
    w=1/g.groupby("site").site.transform("size")
    def std(x):
        x=x.astype(float);mu=np.average(x,weights=w);sd=np.sqrt(np.average((x-mu)**2,weights=w))
        return (x-mu)/sd if sd>1e-12 else x*0.
    X=pd.DataFrame({k:std(g[k]) for k in cols},index=g.index)
    X=X.loc[:,X.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(g.method,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    wanted=["const"]+[k for k in focal if k in X]
    order=wanted+[k for k in X if k not in wanted];chosen=[]
    for col in order:
        if np.linalg.matrix_rank(X[chosen+[col]].to_numpy())>len(chosen):chosen.append(col)
    return X[chosen],w,std

def fit():
    raw=pd.read_csv(OUT/"water_input.csv",low_memory=False)
    p=pd.read_csv("edna_fdis_results/fdis_metrics.csv")
    d=raw.merge(p,on="series",validate="many_to_many",suffixes=("","_trait"))
    assert not d.duplicated(["series","mode","observation_setting"]).any()
    d["trait_coverage"]=d.coverage_trait
    d["richness"]=np.log(d.matched.where(d.matched>0))
    d["source_richness"]=np.log(d.source_taxa.where(d.source_taxa>0))
    d=preprocess(d);d.to_csv(OUT/"same_trait_matched.csv",index=False)
    res=[];frames=[]
    # Primary support is fixed before effects: actual pairs, same species and rows.
    settings=[("observed12","five_half",5,.5),("observed18","five_half",5,.5),
           ("observed12","three_half",3,.5),("observed12","ten_half",10,.5)]
    extras={"dry6_excess":["dry6_null","dry6_support"],"wet3_excess":["wet3_null","wet3_support"],
            "continuity":["continuity_support"],"calendar_excess":["calendar_support"]}
    for mode in ["Re","Ori"]:
        for obs,nlabel,nmin,cmin in settings:
            q=d[(d["mode"]==mode)&(d.observation_setting==obs)&d.matched.ge(nmin)&d.trait_coverage.ge(cmin)]
            for model in ["target","joint"]:
                for target in (list(FOCAL) if model=="target" else ["joint"]):
                    terms=FEATURES if model=="joint" else [target]
                    xcols=list(dict.fromkeys(BASE_COLS+BASE_M+terms+[c for t in terms for c in extras[t]]))
                    ys=["richness","source_richness","all_fdis","locomotion_fdis","feeding_fdis"]
                    g0=q.replace([np.inf,-np.inf],np.nan).dropna(subset=xcols+ys+["RivID","site","method"]).copy()
                    g0=g0[g0.groupby("method").method.transform("size")>=3]
                    frames.append({"mode":mode,"obs":obs,"trait_support":nlabel,"model":model,"target":target,"scope":"candidate","n":len(g0),"sites":g0.site.nunique(),"rivers":g0.RivID.nunique()})
                    if len(g0)<50 or g0.RivID.nunique()<8:continue
                    scopes=[("all",g0)]
                    if obs=="observed12" and nlabel=="five_half" and model=="target":
                        scopes += [(f"leave_out:{k}",g0[g0.Continent.ne(k)]) for k in sorted(g0.Continent.dropna().unique())]
                    for scope,g in scopes:
                        if g.RivID.nunique()<8:continue
                        for adj in ([False,True] if scope=="all" and obs=="observed12" and nlabel=="five_half" else [False]):
                            X,w,std=design(g,xcols+["trait_coverage"]*adj,terms)
                            if not all(t in X for t in terms) or len(g)<X.shape[1]+12:continue
                            yy={y:std(g[y]) for y in ys}
                            yy.update({"rich_minus_"+k:yy["richness"]-yy[k+"_fdis"] for k in ["all","locomotion","feeding"]})
                            frames.append({"mode":mode,"obs":obs,"trait_support":nlabel,"model":model,"target":target,"scope":scope,"coverage_adjusted":adj,"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique()})
                            for y,v in yy.items():
                                if v.std()<1e-12:continue
                                f=sm.WLS(v,X,weights=w).fit(cov_type="cluster",cov_kwds={"groups":g.RivID},use_t=True);ci=f.conf_int()
                                for t in terms:
                                    if not np.isfinite([f.params[t],ci.loc[t,0],ci.loc[t,1],f.pvalues[t]]).all():continue
                                    res.append({"mode":mode,"obs":obs,"trait_support":nlabel,"model":model,"target":target,"scope":scope,"coverage_adjusted":adj,"endpoint":y,"term":t,"beta":float(f.params[t]),"lo":float(ci.loc[t,0]),"hi":float(ci.loc[t,1]),"p":float(f.pvalues[t]),"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique()})
    e=pd.DataFrame(res);pd.DataFrame(frames).to_csv(OUT/"fit_frames.csv",index=False)
    if len(e):
        e["holm_p"]=e.groupby(["mode","obs","trait_support","model","scope","coverage_adjusted","endpoint"]).p.transform(lambda v:multipletests(v,method="holm")[1])
        exact=e[(e["mode"]=="Re")&(e.obs=="observed12")&(e.trait_support=="five_half")&(e.model=="target")&(e.scope=="all")&~e.coverage_adjusted].copy()
        focal=exact[[(t=="dry6_excess" and y=="rich_minus_locomotion") or (t=="wet3_excess" and y=="all_fdis") or (t=="continuity" and y=="locomotion_fdis") for t,y in zip(exact.term,exact.endpoint)]].copy()
        if len(focal):focal["holm_across_three_focal"]=np.minimum(1,multipletests(focal.p,method="holm")[1]) if len(focal)==3 else np.minimum(1,focal.p*3)
        contrasts=exact[[(t in FOCAL and y=="rich_minus_"+FOCAL[t]) for t,y in zip(exact.term,exact.endpoint)]].copy()
        if len(contrasts):contrasts["holm_across_three_contrasts"]=multipletests(contrasts.p,method="holm")[1] if len(contrasts)==3 else np.minimum(1,contrasts.p*3)
    else:exact=focal=contrasts=e
    e.to_csv(OUT/"effects.csv",index=False)
    dump(OUT/"summary.json",{"status":"FIT" if len(exact) else "INSUFFICIENT_PRIMARY_SUPPORT","primary":exact.to_dict("records"),"focal":focal.to_dict("records"),"contrasts":contrasts.to_dict("records"),"frames":frames})
    print("OBSERVED_FDIS_FOCAL "+focal.to_json(orient="records"),flush=True)
    print("OBSERVED_FDIS_CONTRASTS "+contrasts.to_json(orient="records"),flush=True)
    print("OBSERVED_FDIS_PRIMARY "+exact.to_json(orient="records"),flush=True)

def selftest():
    mm=[f"{2018+i//12}_{i%12+1:02d}" for i in range(36)]
    a=np.tile(np.tile(np.r_[np.zeros(6),np.full(6,100)],3)[:,None],(1,SIDE*SIDE)).astype(np.uint8)
    b=np.tile(np.tile(np.array([0,100]),18)[:,None],(1,SIDE*SIDE)).astype(np.uint8)
    # Delete a whole month each year; the observed-mask conditional reference remains feasible.
    a[[7,19,31]]=255;b[[7,19,31]]=255
    x=obs_metrics(a,mm,12,.3);y=obs_metrics(b,mm,12,.3)
    assert x["status"]==y["status"]=="AMOUNT_OK"
    assert x["dry6_excess"]>y["dry6_excess"] and x["wet3_excess"]>y["wet3_excess"]
    assert obs_metrics(np.full_like(a,255),mm,12,.3)["status"]=="LOW_AMOUNT_SUPPORT"
    assert np.isclose(x["mean_amount"],15/33) and np.isclose(y["mean_amount"],15/33)
    print("Observed-mask chronology self-test: whole months missing, amount preserved, order distinguished")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["exposures","fit","test"]);p.add_argument("--shards",default="edna_shards");a=p.parse_args()
    if a.mode=="exposures":exposures(a.shards)
    elif a.mode=="fit":fit()
    else:selftest()
