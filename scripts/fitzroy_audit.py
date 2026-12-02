"""Acquire official paired Fitzroy River community workbooks for schema audit.
Non-commercial research only; do not redistribute source workbooks.
"""
import argparse
import datetime as dt
import hashlib
import io
import json
import re
from pathlib import Path
from urllib.parse import urljoin, urlparse, unquote
from html.parser import HTMLParser
import requests
import openpyxl

DATA={
"floodplain":{
"doi":"10.26182/hn8y-pb39",
"landing":"https://research-repository.uwa.edu.au/en/datasets/fitzroy-river-floodplain-fish-data-set/",
"filename":"Fitzroy_River_Floodplain_Fish_data.xlsx",
"license":"CC BY-NC-SA"},
"river":{
"doi":"10.26182/5f4h-5s63",
"landing":"https://research-repository.uwa.edu.au/en/datasets/fitzroy-river-fish-dataset/",
"filename":"Fitzroy_Fish_Data_NESP.xlsx",
"license":"CC BY-NC-SA"}
}
class Links(HTMLParser):
    def __init__(self):
        super().__init__(); self.urls=[]
    def handle_starttag(self,tag,attrs):
        if tag!="a":return
        d=dict(attrs)
        if "href" in d:self.urls.append(d["href"])

def acquire(label,out):
    d=DATA[label]
    session=requests.Session()
    session.headers["User-Agent"]="suiiki-academic-data-audit/1.0"
    errors=[];links=[]
    for url in (d["landing"],"https://doi.org/"+d["doi"]):
        try:
            r=session.get(url,timeout=50);r.raise_for_status()
            p=Links();p.feed(r.text)
            links.extend(urljoin(r.url,a) for a in p.urls if d["filename"].lower() in unquote(a).lower())
        except Exception as e:errors.append(str(e))
    links=list(dict.fromkeys(links))
    if not links:raise RuntimeError("Official file link not discoverable: "+"; ".join(errors))
    for link in links:
        if urlparse(link).scheme!="https" or not urlparse(link).hostname.endswith(".uwa.edu.au"):continue
        try:
            r=session.get(link,timeout=90);r.raise_for_status()
            if not r.content.startswith(b"PK"):raise ValueError("Not an XLSX archive")
            wb=openpyxl.load_workbook(io.BytesIO(r.content),read_only=True,data_only=True)
            out.mkdir(parents=True,exist_ok=True)
            (out/d["filename"]).write_bytes(r.content)
            return wb,{"doi":d["doi"],"license":d["license"],"url":r.url,
                       "sha256":hashlib.sha256(r.content).hexdigest(),"bytes":len(r.content)}
        except Exception as e:errors.append(str(e))
    raise RuntimeError("Official workbook acquisition failed: "+"; ".join(errors))

def value(x):
    if x is None:return None
    if isinstance(x,(dt.date,dt.datetime)):return x.isoformat()
    if isinstance(x,(bool,int,float)):return x
    return str(x)[:240]

def inspect(wb):
    sheets=[]
    for sh in wb:
        rows=[list(r) for r in sh.iter_rows(values_only=True)]
        nonempty=[r for r in rows if any(x is not None for x in r)]
        n=max((len(r) for r in nonempty),default=0)
        headers=[]
        for i,r in enumerate(nonempty[:6]):
            if sum(isinstance(v,str) for v in r)>=2:
                headers.append({"nonempty_row_index":i+1,"labels":[str(x)[:180] if isinstance(x,str) else None for x in r]})
        hints={}
        # Locate candidate field names; not asserting semantic roles.
        words={"date":r"\b(date|year|month|day|season)\b",
               "coordinate":r"(latitude|longitude|\blat\b|\blon\b|easting|northing|gps|coord)",
               "site":r"\b(site|pool|station|reach|location|event|sample)\b",
               "effort":r"(effort|gear|method|pass|electro|seine|area sampled)",
               "hydrology":r"(connect|inund|flood|persist|depth|flow|discharge|water|distanc)",
               "fish":r"(species|taxon|count|catch|abund|length|biomass|fish)"}
        for label,p in words.items():
            q=[{"row":h["nonempty_row_index"],"column":j+1,"label":x}
                for h in headers for j,x in enumerate(h["labels"])
                if x and re.search(p,x,re.I)]
            if q:hints[label]=q
        # Read top rows only to inspect workbook conventions; not publishing catches
        # or exact coordinates in logs. Header strings may include actual taxon names.
        sheets.append({"sheet":sh.title,"nonempty_rows":len(nonempty),"columns":n,
            "header_candidates":headers,"semantic_hints":hints})
    return sheets

def run(label,out):
    wb,receipt=acquire(label,out/"source")
    receipt["dataset"]=label
    receipt["sheets"]=inspect(wb)
    wb.close()
    (out/"schema.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("FITZROY_SCHEMA "+json.dumps(receipt,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--dataset",choices=DATA,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);run(a.dataset,a.out)
