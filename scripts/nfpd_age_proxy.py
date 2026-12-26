"""Calibrate length-as-age-label proxy without reading endpoint changes."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
SPECIES=("Leuciscus cephalus","Rutilus rutilus","Leuciscus leuciscus","Gobio gobio","Perca fluviatilis","Esox lucius","Cottus gobio","Barbatula barbatula","Phoxinus phoxinus","Barbus barbus","Alburnus alburnus")
KEY=["SURVEY_ID","SURVEY_SPECIES_ID","SPECIES_ID"]
def fold(x):return int.from_bytes(hashlib.sha256(("nfpd-age-v1:"+str(int(x))).encode()).digest()[:8],"big")%10
def target(s):
    a=s.astype("string").str.strip()
    return np.where(a.eq("0+").fillna(False),0,np.where(a.str.fullmatch(r"(?:[1-9]\d*\+|>[01]\+|>[2-9]\d*\+)",na=False),1,-1))
def rates(x,cut):
    z=x.copy()
    z["correct"]=np.where(z.age.eq(0),z.length<cut,z.length>=cut)
    # Equal weight for each site within each class, not each fish.
    v=z.groupby(["age","SITE_ID"]).correct.mean().groupby(level=0).mean()
    return {"young":float(v.get(0,np.nan)),"older":float(v.get(1,np.nan)),"ba":float(v.mean()) if len(v)==2 else None}
def counts(x):
    return {str(k):{"fish":int((x.age==k).sum()),"sites":int(x.loc[x.age==k,"SITE_ID"].nunique()),"years":int(x.loc[x.age==k,"year"].nunique())} for k in (0,1)}
def enough(x,n,s,y):
    return all(v["fish"]>=n and v["sites"]>=s and v["years"]>=y for v in counts(x).values())
def main(root,receipt,frame,out):
    out.mkdir(parents=True,exist_ok=True)
    rc=json.loads(receipt.read_text())
    for job in rc["jobs"]:
        kind=job["receipt"]["kind"]
        if kind not in ("counts","individual"):continue
        for f in job["receipt"]["files"]:
            p=root/kind/f["file"]
            with p.open("rb") as z:sha=hashlib.file_digest(z,"sha256").hexdigest()
            assert p.stat().st_size==f["bytes"] and sha==f["sha256_observed"]
    q=pd.read_csv(frame,dtype={"SITE_ID":"int64","SURVEY_ID":"int64"})
    # The archived 94,653 is pre-continuity eligibility; the emitted
    # frame additionally excludes duplicate species/site/year rows.
    support=pd.read_csv(frame.parent/"size_support.csv")
    expected=support.set_index("species").surveys.sort_index()
    actual=q.groupby("LATIN_NAME").size().sort_index()
    assert len(q)<=94653 and expected.index.tolist()==actual.index.tolist() and np.array_equal(expected.to_numpy(),actual.to_numpy()),"frozen per-species support frame counts"
    print("NFPD_FRAME_AUDIT "+json.dumps({"emitted_frame_rows":len(q),"pre_continuity_rows":94653,"species":len(expected)}),flush=True)
    assert not q.duplicated(["LATIN_NAME","SITE_ID","year"]).any()
    q=q[q.LATIN_NAME.isin(SPECIES)].copy()
    q["fold"]=q.SITE_ID.map(fold)
    c=pd.read_csv(next((root/"counts").glob("FW_*.zip")),usecols=KEY+["SITE_ID","LATIN_NAME"],low_memory=False)
    c["LATIN_NAME"]=c.LATIN_NAME.astype("string").str.strip()
    c=c.dropna(subset=KEY+["SITE_ID"])
    c=c[~c.duplicated(KEY,keep=False)]
    match=["SURVEY_ID","SITE_ID","LATIN_NAME"]
    c=c[~c.duplicated(match,keep=False)]
    mapping=q.merge(c,on=match,how="inner",validate="one_to_one")
    print("NFPD_MAPPING_AUDIT "+json.dumps({"candidate_frame_rows":len(q),"unambiguous_count_keys":len(mapping),"unmatched":len(q)-len(mapping)}),flush=True)
    # Any source ambiguity is excluded on the same basis from outcome support.
    q=q.merge(mapping[match],on=match,how="inner",validate="one_to_one")
    # Outcome sites (hash 6-9) are not opened for calibration; labels only at
    # sites 0-5. Training sites 0-3 and validation sites 4-5 never overlap.
    cal=mapping[mapping.fold.lt(6)][KEY+["SITE_ID","LATIN_NAME","year","month","fold"]]
    parts=[];seen=set()
    for chunk in pd.read_csv(next((root/"individual").glob("FW_*.zip")),usecols=KEY+["RUN_NUMBER","LW_MEASURED_ID","FISH_LENGTH","AGE_BAND"],chunksize=300000,low_memory=False):
        chunk=chunk[chunk.RUN_NUMBER.eq(1)&chunk.AGE_BAND.notna()].copy()
        chunk=chunk.merge(cal,on=KEY,how="inner",validate="many_to_one")
        chunk["age"]=target(chunk.AGE_BAND)
        chunk["length"]=pd.to_numeric(chunk.FISH_LENGTH,errors="coerce")
        chunk=chunk[chunk.age.ge(0)&chunk.length.gt(0)&chunk.LW_MEASURED_ID.notna()]
        ids=chunk.LW_MEASURED_ID.tolist()
        assert len(ids)==len(set(ids)) and not seen.intersection(ids),"duplicate labelled measurement ID"
        seen.update(ids)
        parts.append(chunk[["SITE_ID","LATIN_NAME","year","month","fold","age","length"]])
    a=pd.concat(parts,ignore_index=True);rows=[]
    for (sp,m),g in a.groupby(["LATIN_NAME","month"]):
        tr=g[g.fold.lt(4)&g.year.le(2015)]
        vs=g[g.fold.ge(4)&g.year.le(2015)]
        vt=g[g.fold.ge(4)&g.year.ge(2016)]
        row={"species":sp,"month":int(m),"train":counts(tr),"held_site":counts(vs),"held_site_future":counts(vt),"status":"INSUFFICIENT_LABEL_SUPPORT"}
        if enough(tr,100,10,3) and enough(vs,50,5,2) and enough(vt,50,5,2):
            # Compute train balanced accuracy without any chronological abundance outcomes.
            candidates=np.arange(5,1005,5)
            best=None
            # Weighted class-level distribution: each site equally represented.
            weights=1/tr.groupby(["age","SITE_ID"]).age.transform("size")
            for cut in candidates:
                z=np.where(tr.age.eq(0),tr.length<cut,tr.length>=cut)
                denom=weights.groupby(tr.age).sum()
                score=(pd.Series(z.astype(float),index=tr.index)*weights).groupby(tr.age).sum()/denom
                ba=float(score.mean())
                if best is None or ba>best[0]+1e-12:best=(ba,int(cut))
            cut=best[1];v=rates(vs,cut);f=rates(vt,cut)
            passed=all(x["ba"]>=.8 and x["young"]>=.75 and x["older"]>=.75 for x in (v,f))
            row.update({"cut_mm":cut,"train_ba":best[0],"held_site_metrics":v,"held_site_future_metrics":f,"status":"QUALIFIED_PROXY" if passed else "ACCURACY_GATE_FAIL"})
        rows.append(row)
    good={(v["species"],v["month"]):v["cut_mm"] for v in rows if v["status"]=="QUALIFIED_PROXY"}
    # Count chronological support on outcome sites using metadata only. No length outcomes open.
    q=q[q.fold.ge(6)].copy();q["qualified"]=[(s,m) in good for s,m in zip(q.LATIN_NAME,q.month)]
    z=q[q.qualified].sort_values(["LATIN_NAME","SITE_ID","year"])
    g=z.groupby(["LATIN_NAME","SITE_ID"],sort=False)
    fields=["month","SURVEY_METHOD","SURVEY_STRATEGY","NO_OF_RUNS"]
    p=g[fields+["year"]].shift(1);p2=g[fields+["year"]].shift(2)
    z["triple"]=z.year.eq(p.year+1)&z.year.eq(p2.year+2)&z[fields].eq(p[fields]).all(axis=1)&z[fields].eq(p2[fields]).all(axis=1)
    support=[]
    for sp,v in z.groupby("LATIN_NAME"):
        t=v[v.triple];support.append({"species":sp,"rows":len(v),"triplets":len(t),"sites":int(t.SITE_ID.nunique()),"years":int(t.year.nunique()),"late_triplets":int(t.year.ge(2016).sum())})
    result={"labelled_fish":len(a),"candidate_species":list(SPECIES),"calibration_month_cells":len(rows),"qualified_cells":len(good),"thresholds":rows,"outcome_metadata_support":support,"scope":"Age-label proxy only; unknown age protocol, exact 0+ vs older plus labels; no outcome or flow fitted, sites withheld deterministically."}
    (out/"age_proxy.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("NFPD_AGE_PROXY "+json.dumps({**result,"thresholds":[v for v in rows if v["status"]!="INSUFFICIENT_LABEL_SUPPORT"]},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["root","receipt","frame","out"]:p.add_argument("--"+k,type=Path,required=True)
    x=p.parse_args();main(x.root,x.receipt,x.frame,x.out)
