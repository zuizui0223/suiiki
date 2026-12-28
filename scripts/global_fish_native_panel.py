"""Exact-ID join and native basin trait coverage; response-free with respect to hydrology."""
import hashlib,io,json,zipfile
from pathlib import Path
import pandas as pd,numpy as np
p=Path("global_sources");o=Path("fish_panel");o.mkdir(exist_ok=True)
trait=p/"figshare/24316816/data_myers.csv";basin=p/"figshare/5245072/data to Figshare.zip"
for f,h in [(trait,"6cfb4fa3b53bbc8ce4978dceef4660256282c9d414ea7a9a2daf2413cf5c0a50"),(basin,"27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba")]:
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==h
t=pd.read_csv(trait,low_memory=False)
with zipfile.ZipFile(basin) as z:
    def read(name):
        raw=z.read(name)
        try:return pd.read_csv(io.BytesIO(raw),sep=";",dtype=str)
        except UnicodeDecodeError:return pd.read_csv(io.BytesIO(raw),sep=";",dtype=str,encoding="latin1")
    d=read("Occurrence_Table.csv");b=read("Drainage_Basins_Table.csv")
assert d.shape==(110569,7) and b.shape==(3119,9)
d=d.rename(columns={"1.Basin.Name":"basin","3.Native.Exotic.Status":"native_status","5.Fishbase.Species.Code":"code","6.Fishbase.Valid.Species.Name":"valid_name","7.Occurrence.Status":"status"})
b=b.rename(columns={"1.Basin.Name":"basin"})
def count(s):return s.fillna("<NA>").value_counts().astype(int).to_dict()
summary={"source_rows":{"traits":len(t),"occurrences":len(d),"basins":len(b)},"native_status":count(d.native_status),"occurrence_status":count(d.status),"basin_name_duplicates":int(b.basin.duplicated(keep=False).sum())}
assert b.basin.notna().all()
ambig=set(b.loc[b.basin.duplicated(keep=False),"basin"])
t["code"]=pd.to_numeric(t.SpecCode,errors="coerce").astype("Int64")
d["code"]=pd.to_numeric(d.code,errors="coerce").astype("Int64")
q=d[d.native_status.str.lower().eq("native")&d.status.str.lower().eq("valid")&~d.basin.isin(ambig)].copy()
summary["native_valid_rows"]=len(q)
summary["native_valid_no_id"]=int(q.code.isna().sum())
# Retain a species identifier for coverage denominator even if code unavailable.
q["sp"]=np.where(q.code.notna(),"id:"+q.code.astype(str),"name:"+q.valid_name.fillna("").astype(str))
q=q[q.sp.ne("name:")].drop_duplicates(["basin","sp"])
t=t[t.code.notna()].copy();ambig_ids=set(t.loc[t.code.duplicated(keep=False),"code"])
summary["ambiguous_trait_codes"]=len(ambig_ids)
t=t[~t.code.isin(ambig_ids)]
traits=["MBL","AgeMatMin","Longevity","MaxFec","MaxWeight"]
x=q.merge(t[["code","sciname","Family"]+traits],on="code",how="left",validate="many_to_one",indicator=True)
summary["native_basin_species_pairs"]=len(x)
summary["unique_native_codes"]=int(x.code.nunique())
summary["matched_pairs"]=int(x._merge.eq("both").sum())
summary["matched_unique_codes"]=int(x.loc[x._merge.eq("both"),"code"].nunique())
# Code is a stable join key, but disclose name disagreement; exclude from primary coverage.
def norm(s):return s.fillna("").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
agree=norm(x.valid_name).eq(norm(x.sciname))&x._merge.eq("both")
summary["id_and_name_agree_pairs"]=int(agree.sum())
summary["id_name_disagree_pairs"]=int((x._merge.eq("both")&~agree).sum())
x["strict_match"]=agree
for k in traits:
    x[k]=pd.to_numeric(x[k],errors="coerce").where(agree)
    x[k]=x[k].where(np.isfinite(x[k])&x[k].gt(0))
rows=[]
for basin,g in x.groupby("basin"):
    r={"basin":basin,"native_species":len(g),"strict_matches":int(g.strict_match.sum())}
    for k in traits:
        v=g[k].dropna()
        r.update({k+"_n":len(v),k+"_coverage":len(v)/len(g),k+"_log_median":float(np.log(v).median()) if len(v) else np.nan})
    rows.append(r)
panel=pd.DataFrame(rows)
summary["basins_with_native_species"]=len(panel)
summary["trait_support"]={k:{"unique_species":int(x.loc[x[k].notna(),"code"].nunique()),"pairs":int(x[k].notna().sum()),"basins_any":int(panel[k+"_n"].gt(0).sum()),"basins_min5_and_50pct":int((panel[k+"_n"].ge(5)&panel[k+"_coverage"].ge(.5)).sum())} for k in traits}
x.drop(columns="_merge").to_csv(o/"native_basin_species_traits.csv",index=False)
panel.to_csv(o/"native_basin_trait_coverage.csv",index=False)
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("FISH_NATIVE_PANEL "+json.dumps(summary),flush=True)
