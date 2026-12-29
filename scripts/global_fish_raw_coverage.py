"""Candidate source overlap audit, not an imputation or pooled trait model."""
import json,hashlib
from pathlib import Path
import pandas as pd,numpy as np
o=Path("fishbase_coverage");o.mkdir(exist_ok=True)
root=Path("fishbase_extension");src=json.loads((root/"summary.json").read_text())
assert src["version"]=="cboettig/fishbase/fb/v26.06/"
def load(t):
    f=root/(t+".parquet")
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==src["tables"][t]["sha256"]
    a=pd.read_parquet(f)
    if "Speccode" in a:a=a.rename(columns={"Speccode":"SpecCode"})
    return a
def norm(s):return s.fillna("").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
b=pd.read_csv("macro_spatial/basin_macro_panel.csv",usecols=["basin","region","basin_coverage"])
p["SpecCode"]=pd.to_numeric(p.code,errors="coerce")
sp=load("species");assert sp.SpecCode.is_unique
sp["current_name"]=sp.Genus+" "+sp.Species
p=p.merge(sp[["SpecCode","current_name"]],on="SpecCode",how="left",validate="many_to_one")
p["current_name_agrees"]=norm(p.valid_name).eq(norm(p.current_name))&p.current_name.notna()
m=load("maturity");f=load("fecundity");pc=load("popchar");pg=load("popgrowth")
def qualified(a,col,ref,extra=None):
    d=a.copy();v=pd.to_numeric(d[col],errors="coerce");r=pd.to_numeric(d[ref],errors="coerce")
    q=v.gt(0)&np.isfinite(v)&r.gt(0)
    if extra is not None:q=q&extra
    d=d.loc[q].copy();d["value"]=v[q];return d
# Non-equivalent endpoints are kept separate. Even reference-backed numbers are not certified direct measurements.
sources={
 "maturity_min":("AgeMatMin",qualified(m,"AgeMatMin","AgeMatRef")),
 "maturity_50pct":("AgeMatMin",qualified(m,"tm","MaturityRefNo")),
 "longevity_wild":("Longevity",qualified(sp,"LongevityWild","LongevityWildRef")),
 "popchar_max_age":("Longevity",qualified(pc,"tmax","PopCharRefNo")),
 "fecundity_max":("MaxFec",qualified(f,"FecundityMax","FecundityRef"))
}
summary={"version":src["version"],"pairs":len(p),"name_agree_pairs":int(p.current_name_agrees.sum()),"scope":"Candidate reference-backed source coverage only; no new trait values merged; maturity 50% differs from minimum; popchar quality and fecundity type require review.","field_categories":{k:a[c].fillna("<NA>").astype(str).value_counts().head(30).astype(int).to_dict() for k,a,c in [("popchar_tmax_quality",pc,"tmaxQuality"),("fecundity_type",f,"FecundityType"),("popgrowth_data",pg,"Data"),("maturity_sex",m,"Sex")]},"sources":{}}
for label,(old,a) in sources.items():
    eligible=set(a.SpecCode)
    raw=p.current_name_agrees&p.SpecCode.isin(eligible)
    prior=p[old].notna()
    pp=p[["basin","SpecCode"]].copy();pp["prior"]=prior;pp["raw"]=raw;pp["either"]=prior|raw
    g=pp.groupby("basin").agg(n=("prior","size"),old=("prior","sum"),raw=("raw","sum"),either=("either","sum")).reset_index().merge(b,on="basin",how="inner",validate="one_to_one")
    g.to_csv(o/(label+"_coverage.csv"),index=False)
    rr={"source_rows_ref_positive":len(a),"native_exact_ids_raw":int(p.loc[raw,"SpecCode"].nunique()),"new_exact_ids_not_in_old":int(p.loc[raw&~prior,"SpecCode"].nunique()),"thresholds":{}}
    for cut in [.2,.5,.8]:
        gg=g[g.basin_coverage.ge(cut)]
        rr["thresholds"][str(cut)]={k:gg.loc[gg[k].ge(5)&(gg[k]/gg.n).ge(.5),"region"].value_counts().astype(int).to_dict() for k in ["old","raw","either"]}
    summary["sources"][label]=rr
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("FISHBASE_COVERAGE "+json.dumps(summary),flush=True)
