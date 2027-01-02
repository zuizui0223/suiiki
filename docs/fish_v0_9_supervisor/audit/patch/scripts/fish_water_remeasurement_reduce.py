"""Fixed 361-basin descriptor remeasurement, matched-support contrasts and uncertainty.
All response data and covariates except contemporary water summaries remain frozen.
"""
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from fish_water_remeasurement_frame import panel,N_ORIGINAL,N_FRESH

MONTHS=[f"{y}_{m:02}" for y in range(2019,2025) for m in range(1,13)]
WATER=["observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_fraction","recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
B=["log_area","abs_lat","bio1","bio4","bio15","log_river_density","stable_snap_coverage","dynamic_snap_coverage","low_precip","coverage","observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_amount","mean_fraction"]
T=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
S=["straight_far20","graph_far20"]
I=[("calendar_excess","graph_far20"),("dry6_excess","graph_far20"),("wet3_excess","graph_far20")]
Y=["richness","native_richness","all_fdis","locomotion_fdis","feeding_fdis","all_ses","locomotion_ses","feeding_ses","local_nnd_ses","red_ses","unique_ses"]
CONTRASTS={"rich_minus_loco":("richness","locomotion_fdis"),"loco_minus_feeding":("locomotion_fdis","feeding_fdis"),"red_minus_unique":("red_ses","unique_ses")}
FOCAL={("M3_isolation","local_nnd_ses","wet3_excess"):-1,("M3_isolation","all_fdis","wet3_excess"):-1,
       ("M3_isolation","locomotion_fdis","continuity"):1,("M3_isolation","loco_minus_feeding","continuity"):1,
       ("M3_isolation","rich_minus_loco","dry6_excess"):1,("M3i_interaction","red_minus_unique","calendar_excess*graph_far20"):-1}
# Exact frozen conditional probabilities, for every possible number of observed states.
PROB=np.zeros((13,13,7))
for k in range(13):
    for n in range(k,13):
        for h in range(1,min(n,k,6)+1):
            PROB[k,n,h]=math.comb(k,h)/math.comb(n,h)

def pooled(v,k,min_draws,min_pairs):
    x,y=v[:,:-k],v[:,k:];ok=np.isfinite(x)&np.isfinite(y);n=ok.sum(1)
    x=np.where(ok,x,0);y=np.where(ok,y,0)
    xx=(x*x).sum(1)-x.sum(1)**2/np.maximum(n,1)
    yy=(y*y).sum(1)-y.sum(1)**2/np.maximum(n,1)
    xy=(x*y).sum(1)-x.sum(1)*y.sum(1)/np.maximum(n,1)
    q=(n>=4)&(xx>1e-10)&(yy>1e-10)
    return float(xy[q].sum()/np.sqrt(xx[q].sum()*yy[q].sum())) if q.sum()>=min_draws and n[q].sum()>=min_pairs else np.nan

def spells(v):
    valid=np.isfinite(v)
    n=valid.reshape(-1,3,12).sum(2);wet=(v.reshape(-1,3,12)==1).sum(2)
    rows={}
    for length in (2,3,6):
        w=np.lib.stride_tricks.sliding_window_view(v,length,axis=1); good=np.isfinite(w).all(-1)
        for state,label in ((0,"dry"),(1,"wet")):
            k=wet if state else n-wet
            q=good&(w[:,:,0]==state);obs_den=int(q.sum())
            obs_num=int((q&(w==state).all(-1)).sum())
            exp_num=exp_den=0.
            for start in range(37-length):
                ok=good[:,start]
                yrs,cnt=np.unique(np.arange(start,start+length)//12,return_counts=True)
                exp_den+=PROB[k[ok,start//12],n[ok,start//12],1].sum()
                vals=np.ones(ok.sum())
                for yr,c in zip(yrs,cnt):vals*=PROB[k[ok,yr],n[ok,yr],c]
                exp_num+=vals.sum()
            name=label+str(length); null=exp_num/exp_den if exp_den>0 else np.nan
            rows[name+"_n"]=obs_den;rows[name+"_draws"]=int(q.any(1).sum())
            rows[name+"_null"]=null;rows[name+"_excess"]=obs_num/obs_den-null if obs_den else np.nan
    p=np.divide(wet,n,out=np.zeros_like(wet,dtype=float),where=n>0)
    a=b=0.;pairs=0
    for y1,y2 in ((0,1),(1,2),(0,2)):
        s=v[:,y1*12:(y1+1)*12];t=v[:,y2*12:(y2+1)*12]
        ok=np.isfinite(s)&np.isfinite(t);count=ok.sum(1)
        a+=np.sum(ok&(s==t));b+=np.sum(count*(p[:,y1]*p[:,y2]+(1-p[:,y1])*(1-p[:,y2])));pairs+=int(count.sum())
    rows["calendar_excess"]=(a-b)/pairs if pairs else np.nan
    rows["interannual_variance"]=float(np.nanmean(np.nanvar(np.where(n>0,p,np.nan),axis=1)))
    return rows

def descriptor(raw):
    # As in original pooled chronology: >=12 months for a draw. At higher
    # intensities scale the support-count floors by planned n/24.
    nplan=len(raw);s=nplan/24
    v=np.full(raw.shape,np.nan);v[raw==1]=0.;v[raw==2]=1.
    v=v[np.isfinite(v).sum(1)>=12]
    q={"planned_draws":nplan,"qualified_draws":len(v),"raw_observed_fraction":float(np.isin(raw,[1,2]).mean())}
    if len(v)<12*s:return {**q,"status":"DRAW_COVERAGE"}
    vals=v.reshape(-1,3,12);count=np.isfinite(vals).sum(0)
    if (count>=3*s).sum()<24 or ((count>=3*s).sum(0)<2).any():return {**q,"status":"CALENDAR_COVERAGE"}
    means=np.divide(np.nansum(vals,axis=0),count,out=np.full((3,12),np.nan),where=count>=3*s)
    avg=float(np.nanmean(np.nanmean(means,axis=0)));rates=np.nanmean(v,axis=1)
    l1=pooled(v,1,6*s,36*s);l12=pooled(v,12,6*s,36*s)
    if not np.isfinite(l1+l12):return {**q,"status":"LAG_SUPPORT"}
    a=spells(v)
    if any(a[f"{state}{h}_n"]<12*s or a[f"{state}{h}_draws"]<3*s for h in (2,3,6) for state in ("dry","wet")):
        return {**q,**a,"status":"SPELL_SUPPORT"}
    q.update(a,mean_fraction=avg,recurrence=l12,continuity=l1,within_pixel_variance=float(np.mean(rates*(1-rates))),
             variable_draw_share=float(np.mean((rates>0)&(rates<1))),observed_fraction=float(np.isfinite(v).mean()),status="OK")
    assert np.isfinite([q[k] for k in WATER]).all()
    return q

def load_draws(d):
    ids={b:i for i,b in enumerate(d.basin)}
    raw=np.full((len(d),N_ORIGINAL+N_FRESH,len(MONTHS)),255,np.uint8)
    xy=np.full((len(d),N_ORIGINAL+N_FRESH,2),np.nan)
    present=np.zeros(raw.shape[:2],bool)
    paths=sorted(Path("remeasure_shards").glob("**/*.npz"))
    for p in paths:
        with np.load(p,allow_pickle=False) as f:
            assert f["months"].tolist()==MONTHS and np.isin(f["state"],[0,1,2,255]).all()
            ii=np.array([ids[b] for b in f["basin"]]);jj=f["draw"]
            assert not present[ii,jj].any() and len(set(zip(ii,jj)))==len(ii)
            raw[ii,jj]=f["state"];xy[ii,jj,0]=f["lon"];xy[ii,jj,1]=f["lat"];present[ii,jj]=True
    return raw,xy,present

def fit(d,ref,yr, cohort,condition,period,scale, records,status):
    import statsmodels.api as sm
    from statsmodels.stats.multitest import multipletests
    for model,inter in [("M3_isolation",[]),("M3i_interaction",I)]:
        cols=B+T+S
        stat={"condition":condition,"period":period,"cohort":cohort,"scale":scale,"model":model,"n":len(d),"blocks":d.block.nunique()}
        if len(d)<50 or d.block.nunique()<10 or len(ref)<30:
            status.append({**stat,"status":"INSUFFICIENT"});continue
        mu=ref[cols].mean();sd=ref[cols].std(ddof=0).replace(0,1)
        X=(d[cols]-mu)/sd; A=(ref[cols]-mu)/sd
        for a,b in inter:
            k=a+"*"+b;tmp=A[a]*A[b];X[k]=(X[a]*X[b]-tmp.mean())/(tmp.std(ddof=0) or 1)
        X=X.loc[:,X.std()>1e-10]
        X=pd.concat([X,pd.get_dummies(d.region,drop_first=True,dtype=float)],axis=1)
        X=sm.add_constant(X,has_constant="add")
        if len(d)<X.shape[1]+8 or np.linalg.matrix_rank(X)!=X.shape[1]:
            status.append({**stat,"status":"RANK_OR_SUPPORT"});continue
        yy=(d[Y]-yr[Y].mean())/yr[Y].std(ddof=0).replace(0,1)
        for k,(a,b) in CONTRASTS.items():yy[k]=yy[a]-yy[b]
        terms=[k for k in ["mean_amount","mean_fraction"]+T+S+[a+"*"+b for a,b in inter] if k in X]
        status.append({**stat,"status":"FIT"})
        for k in yy:
            f=sm.OLS(yy[k],X).fit(cov_type="cluster",cov_kwds={"groups":d.block},use_t=True);ci=f.conf_int()
            h=multipletests(f.pvalues[terms],method="holm")[1]
            for t,adj in zip(terms,h):
                direction=FOCAL.get((model,k,t))
                records.append({**stat,"outcome":k,"term":t,"beta":f.params[t],"lo":ci.loc[t,0],"hi":ci.loc[t,1],"p":f.pvalues[t],"holm_p":adj,
                                "r2":f.rsquared,"focal_direction":direction,
                                "same_direction":None if direction is None else bool(f.params[t]*direction>0)})

def self_test():
    a=np.tile(np.r_[np.zeros(6),np.ones(6)],3)[None,:]
    x=spells(a)
    assert x["dry6_excess"]>0 and abs(x["calendar_excess"]-.5)<1e-12
    b=spells(np.ones((1,36)))
    assert b["wet3_excess"]==0 and b["calendar_excess"]==0
    # Check explicit window permutations with missing months against scalar reference.
    rng=np.random.default_rng(47);a=rng.choice([0.,1.,np.nan],size=(13,36),p=[.4,.5,.1])
    z=spells(a)
    for length in (2,3,6):
        for state,label in ((0,"dry"),(1,"wet")):
            den,num,ed,en=0,0,0.,0.
            for row in a:
                n=np.isfinite(row.reshape(3,12)).sum(1);k=(row.reshape(3,12)==state).sum(1)
                for j in range(37-length):
                    if not np.isfinite(row[j:j+length]).all():continue
                    den+=int(row[j]==state);num+=int((row[j:j+length]==state).all())
                    ed+=k[j//12]/n[j//12]
                    yrs,cnt=np.unique(np.arange(j,j+length)//12,return_counts=True)
                    en+=math.prod(math.comb(int(k[y]),int(c))/math.comb(int(n[y]),int(c)) if k[y]>=c else 0 for y,c in zip(yrs,cnt))
            name=label+str(length)
            assert abs(z[name+"_null"]-en/ed)<1e-12
            assert z[name+"_n"]==den and abs(z[name+"_excess"]-(num/den-en/ed))<1e-12
    assert descriptor(np.full((24,36),255,np.uint8))["status"]=="DRAW_COVERAGE"
    x=rng.choice([1,2],(24,36),p=[.6,.4]).astype(np.uint8)
    assert descriptor(x)["status"]=="OK"
    assert abs(descriptor(np.tile(x,(10,1)))["wet3_excess"]-descriptor(x)["wet3_excess"])<1e-12
    print("REMEASUREMENT_TESTS_PASSED",flush=True)

def main():
    self_test()
    o=Path("remeasure_results");o.mkdir(exist_ok=True)
    d,e=panel();early=d[d.basin.isin(e.basin)]
    raw,xy,present=load_draws(d)
    ledger=[]
    for p in sorted(Path("remeasure_shards").glob("**/*.json")):
        ledger.extend(json.loads(p.read_text()))
    pd.DataFrame(ledger).to_csv(o/"source_ledger.csv",index=False)
    frame=pd.read_csv("remeasure_frame/draws.csv")
    assert len(frame)==361*264 and frame.basin.nunique()==361
    expected_tiles=frame.key.nunique()
    summary={"target_basins":361,"expected_tiles":int(expected_tiles),"expected_tile_month_requests":int(expected_tiles*72),
             "received_tile_month_receipts":sum("month" in v for v in ledger),"selected_draws":int(present.sum()),"expected_draws":361*264,
             "acquired_tile_receipts":len({v["tile"] for v in ledger if "tile" in v}),
             "source_status":pd.Series([v["status"] for v in ledger]).value_counts().to_dict(),
             "scope":"fixed basin faunas; historical VER5-0 vs modern v1.5, not independent fauna or isolated sensor/time effect"}
    conditions={"original24":np.arange(24)}
    conditions.update({f"fresh24_{j+1:02}":np.arange(24+j*24,24+(j+1)*24) for j in range(10)})
    conditions.update(fresh96_01=np.arange(24,120),fresh96_02=np.arange(120,216),fresh240=np.arange(24,264))
    metrics=[]; datasets={};records=[];status=[];corrs=[]
    fit(d,early,early,"all361","archived","2022-24","frozen",records,status)
    expected=[-.265037,-.223138,.317836,.376916,.287314,-.251476]
    base=pd.DataFrame(records)
    for key,value in zip(FOCAL,expected):
        m,k,t=key;q=base[(base.model==m)&(base.outcome==k)&(base.term==t)]
        assert len(q)==1 and abs(q.beta.iloc[0]-value)<2e-6,(key,q.beta.tolist(),value)
    for condition,idx in conditions.items():
        for period,sl in [("2019-21",slice(0,36)),("2022-24",slice(36,72))]:
            rr=[]
            for i,b in enumerate(d.basin):
                q=descriptor(raw[i,idx,sl]);coords=xy[i,idx]
                valid=np.isfinite(coords).all(1)
                rr.append({"basin":b,"condition":condition,"period":period,
                           "selected_draws":int(valid.sum()),"unique_pixels":len(np.unique(coords[valid],axis=0)),**q})
            m=pd.DataFrame(rr);metrics.extend(rr)
            q=m[m.status.eq("OK")]
            if len(q):
                h=d.drop(columns=WATER).merge(q[["basin"]+WATER],on="basin",validate="one_to_one")
            else:h=d.iloc[:0].copy()
            datasets[condition,period]=h
            for key in WATER:
                if len(h)>=5:
                    z=d.set_index("basin").loc[h.basin,key].to_numpy();v=h[key].to_numpy()
                    cor=pd.Series(z).corr(pd.Series(v),method="spearman")
                    corrs.append(dict(condition=condition,period=period,term=key,n=len(h),spearman=cor,mean_difference=float(np.mean(v-z)),rmse=float(np.sqrt(np.mean((v-z)**2)))))
        # Main comparison pairs both observations with archived model on the same basin IDs.
        past=datasets[condition,"2019-21"];now=datasets[condition,"2022-24"]
        common=set(past.basin)&set(now.basin)
        if len(common)>=5:
            names=sorted(common)
            p=past.set_index("basin").loc[names];n=now.set_index("basin").loc[names]
            for key in WATER:
                corrs.append(dict(condition=condition,period="past_vs_modern_same_pixels",term=key,n=len(names),
                                  spearman=p[key].corr(n[key],method="spearman"),
                                  mean_difference=float((p[key]-n[key]).mean()),rmse=float(np.sqrt(((p[key]-n[key])**2).mean()))))
        base=d[d.basin.isin(common)]
        fit(base,early,early,"paired_periods",condition,"archived","frozen",records,status)
        for period,g in [("2019-21",past),("2022-24",now)]:
            matched=g[g.basin.isin(common)]
            for cohort,h in [("paired_periods",matched),("period_available",g)]:
                fit(h,early,early,cohort,condition,period,"frozen",records,status)
                ref=g[g.basin.isin(early.basin)]
                fit(h,ref,early,cohort,condition,period,"remeasured_early",records,status)
            fit(d[d.basin.isin(g.basin)],early,early,"period_available",condition,period+"_archived_same_support","frozen",records,status)
    # Fixed common support across three intensities and both eras, not conditioned on outcomes.
    common=set(d.basin)
    for condition in ["fresh24_01","fresh96_01","fresh240"]:
        for period in ["2019-21","2022-24"]:common&=set(datasets[condition,period].basin)
    fit(d[d.basin.isin(common)],early,early,"common_intensity","common","archived","frozen",records,status)
    for condition in ["fresh24_01","fresh96_01","fresh240"]:
        for period in ["2019-21","2022-24"]:
            g=datasets[condition,period];fit(g[g.basin.isin(common)],early,early,"common_intensity",condition,period,"frozen",records,status)
    M=pd.DataFrame(metrics);R=pd.DataFrame(records);F=R[R.focal_direction.notna()].copy()
    M.to_csv(o/"basin_descriptor_support.csv",index=False);R.to_csv(o/"effects.csv",index=False);F.to_csv(o/"focal_effects.csv",index=False)
    pd.DataFrame(status).to_csv(o/"fit_status.csv",index=False);pd.DataFrame(corrs).to_csv(o/"descriptor_agreement.csv",index=False)
    # Report all 10 independent draw groups: not ten independent fauna datasets, no minimum-p gate.
    f=F[(F.condition.str.startswith("fresh24_"))&(F.cohort=="paired_periods")&(F.scale=="frozen")&F.period.isin(["2019-21","2022-24"])]
    if len(f):
        ag=f.groupby(["period","model","outcome","term"]).agg(groups=("beta","size"),median_beta=("beta","median"),min_beta=("beta","min"),max_beta=("beta","max"),same_direction=("same_direction","sum"),median_n=("n","median")).reset_index()
        ag.to_csv(o/"fresh24_effect_spread.csv",index=False)
    support=M.groupby(["condition","period","status"]).size().rename("basins").reset_index()
    support.to_csv(o/"support_counts.csv",index=False)
    summary["common_intensity_basins"]=len(common)
    summary["status"]="EVALUATED_WITH_PARTIAL_OR_COMPLETE_SUPPORT" if ((F.condition!="archived") & F.period.isin(["2019-21","2022-24"])).any() else "NOT_EVALUABLE"
    (o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("REMEASUREMENT_SUMMARY",json.dumps(summary),flush=True)
    print("REMEASUREMENT_FOCAL",F[(F.condition.isin(["archived","original24","fresh96_01","fresh240"]))&(F.scale=="frozen")&(F.cohort.isin(["all361","paired_periods"]))].to_json(orient="records"),flush=True)
    if summary["status"]=="NOT_EVALUABLE":raise RuntimeError("No new evaluable association; see source and support receipts")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
