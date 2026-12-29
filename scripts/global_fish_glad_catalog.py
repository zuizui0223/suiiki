"""Independent public GLAD catalog qualification, not a substitution for GSW occurrence."""
import json,re
from pathlib import Path
import requests
o=Path("glad_qualification");o.mkdir(exist_ok=True)
base="https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o"
session=requests.Session()
report={"source":"https://glad.umd.edu/dataset/global-surface-water-dynamics/","bucket":base,"prefixes":[],"candidate_files":[],"scope":"Public catalog qualification only. GLAD monthly/annual water percentages and class maps are separate estimands, not GSW occurrence."}
def query(prefix):
    r=session.get(base,params={"prefix":prefix,"delimiter":"/","maxResults":1000},timeout=60)
    info={"prefix":prefix,"status":r.status_code}
    if r.ok:
        j=r.json();info.update(directories=j.get("prefixes",[]),objects=[{"name":x["name"],"size":x.get("size"),"generation":x.get("generation")} for x in j.get("items",[])],next_page=bool(j.get("nextPageToken")))
    else:info["response"]=r.text[:300]
    report["prefixes"].append(info);return info
try:
    root=query("water/")
    if root["status"] in (401,403):raise RuntimeError("Public GLAD bucket listing not permitted")
    children=[x for x in root.get("directories",[]) if re.search(r"month|annual|class|dynamic|percent|water",x.split("/")[-2],re.I)]
    for key in children[:12]:
        v=query(key)
        for file in v.get("objects",[]):
            if file["name"].lower().endswith(".tif"):report["candidate_files"].append(file)
        for sub in v.get("directories",[])[:1]:
            vv=query(sub)
            for file in vv.get("objects",[]):
                if file["name"].lower().endswith(".tif"):report["candidate_files"].append(file)
    for file in root.get("objects",[]):
        if file["name"].lower().endswith(".tif"):report["candidate_files"].append(file)
except Exception as e:report["error"]=repr(e)
(o/"catalog.json").write_text(json.dumps(report,indent=2)+"\n")
print("GLAD_CATALOG "+json.dumps({"prefixes":[{"prefix":v["prefix"],"status":v["status"],"directories":v.get("directories",[])[:25],"objects":len(v.get("objects",[]))} for v in report["prefixes"]],"candidate_files":report["candidate_files"][:8],"candidate_count":len(report["candidate_files"]),"error":report.get("error")}),flush=True)
