"""Inventory downloaded fish originals; no inferred column mappings."""
import csv,io,json,hashlib,zipfile
from pathlib import Path
import geopandas as gpd
import pandas as pd
p=Path("global_sources")
trait=p/"figshare/24316816/data_myers.csv"
basin=p/"figshare/5245072/data to Figshare.zip"
for f,h in [(trait,"6cfb4fa3b53bbc8ce4978dceef4660256282c9d414ea7a9a2daf2413cf5c0a50"),(basin,"27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba")]:
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==h
def audit(d):
    return {"rows":len(d),"columns":list(d.columns),"nonmissing":d.notna().sum().astype(int).to_dict(),"sample":json.loads(d.head(2).to_json(orient="records"))}
t=pd.read_csv(trait,low_memory=False)
with zipfile.ZipFile(basin) as z:
    out={"traits":audit(t)}
    for name in ["Drainage_Basins_Table.csv","Occurrence_Table.csv"]:
        raw=z.read(name)
        try: d=pd.read_csv(io.BytesIO(raw),low_memory=False)
        except UnicodeDecodeError:d=pd.read_csv(io.BytesIO(raw),low_memory=False,encoding="latin1")
        out[name]=audit(d)
    z.extractall("fish_basin_original")
g=gpd.read_file("fish_basin_original/Basin042017_3119.shp")
out["geometry"]={"rows":len(g),"crs":str(g.crs),"invalid":int((~g.is_valid).sum()),"empty":int(g.is_empty.sum()),"attributes":audit(g.drop(columns="geometry"))}
o=Path("fish_schema");o.mkdir(exist_ok=True)
(o/"summary.json").write_text(json.dumps(out,indent=2,default=str)+"\n")
print("FISH_SCHEMA "+json.dumps(out,default=str),flush=True)
