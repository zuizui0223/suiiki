"""Audit all candidate survey event endpoints in lake-shore/reservoir BioTIME studies.

Nearby water is a location-uncertainty diagnostic, not permission to snap stations
or assert a route. No use of target follow-up species counts in selection.
"""
import argparse
import csv
import hashlib
import json
import math
import traceback
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from fish_water_pilot import tile,idx
from order_holdout import read as modern_read
from legacy_monthly import read as legacy_read

STUDIES=("644","667")
RADII=(30.,100.,250.)
SHARDS=12
R=6371008.8

def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def eid(st,lat,lon,y,m):
    return hashlib.sha256("|".join(map(str,(st,lat,lon,y,m))).encode()).hexdigest()[:24]

def events(r):
    s=r["study"]
    return [(s,r["source_lat"],r["source_lon"],r["t0_year"],r["t0_month"]),
            (s,r["target_lat"],r["target_lon"],r["t0_year"],r["t0_month"]),
            (s,r["target_lat"],r["target_lon"],r["t1_year"],r["t1_month"])]

def target_key(r):
    return tuple(r[k] for k in ("study","target_lat","target_lon","t0_year","t0_month","t1_year","t1_month"))

def prepare(src,out):
    with (src/"candidate_pairs.csv").open(newline="") as f:rows=list(csv.DictReader(f))
    if len(rows)!=9271:raise ValueError("Frozen candidate count differs")
    rows=[r for r in rows if r["study"] in STUDIES and int(r["source_candidate_species"])>0
          and min(int(r[k]) for k in ("source_t0_sample_ids","target_t0_sample_ids","target_t1_sample_ids"))>0]
    if len(rows)!=3230 or len({target_key(r) for r in rows})!=274:raise ValueError("Frozen broad-water panel differs")
    unique={}
    for r in rows:
        ids=[]
        for e in events(r):
            k=eid(*e)
            z=dict(zip(("study","lat","lon","year","month"),e))
            if k in unique and unique[k]!=z:raise ValueError("Event ID collision")
            unique[k]=z;ids.append(k)
        r["events"]=ids
    out.mkdir(parents=True,exist_ok=True)
    write(out/"events.json",[{"event_id":k,**v} for k,v in sorted(unique.items())])
    write(out/"pairs.json",rows)
    receipt={"events":len(unique),"pairs":len(rows),"target_intervals":274,
             "events_sha256":hashlib.sha256((out/"events.json").read_bytes()).hexdigest(),
             "pairs_sha256":hashlib.sha256((out/"pairs.json").read_bytes()).hexdigest(),
             "by_study":{s:sum(z["study"]==s for z in unique.values()) for s in STUDIES}}
    write(out/"frame.json",receipt);print("FISH_STATION_FRAME "+json.dumps(receipt),flush=True)

def distances(lat,lon,ys,xs):
    phi=math.radians(lat);p=np.radians(ys)[:,None];dl=np.radians(xs-lon)[None,:]
    h=np.sin((p-phi)/2)**2+np.cos(phi)*np.cos(p)*np.sin(dl/2)**2
    return 2*R*np.arcsin(np.sqrt(np.clip(h,0,1)))

def assess(raw,tr,lat,lon):
    a,_,c,_,e,f=tr
    i,j=math.floor((lat-f)/e),math.floor((lon-c)/a)
    if not (0<=i<raw.shape[0] and 0<=j<raw.shape[1]):raise ValueError("Coordinate outside raster")
    v=int(raw[i,j])
    d=distances(lat,lon,f+(np.arange(raw.shape[0])+.5)*e,c+(np.arange(raw.shape[1])+.5)*a)
    def closest(mask):
        return float(d[mask].min()) if mask.any() else None
    x={"exact_class":v,"exact_known_wet":v==2,"exact_possible_wet":v!=1,
       "closest_known_water_center_m":closest(raw==2),"closest_possible_water_center_m":closest(raw!=1),"radius":{}}
    for rad in RADII:
        g=d<=rad
        x["radius"][str(int(rad))]={"pixels":int(g.sum()),"known_wet":bool((g&(raw==2)).any()),
                                   "possible_wet":bool((g&(raw!=1)).any()),
                                   "known_water_fraction":float((g&(raw==2)).sum()/g.sum()) if g.any() else None,
                                   "unknown_fraction":float((g&(raw==0)).sum()/g.sum()) if g.any() else None}
    return x

def process(z):
    lat,lon=float(z["lat"]),float(z["lon"]);y,m=int(z["year"]),int(z["month"])
    # Buffer exceeds largest requested radius by at least one native pixel.
    dy=.33/111.195;dx=dy/math.cos(math.radians(lat))
    box=[lon-dx,lat-dy,lon+dx,lat+dy]
    if not (-180<=box[0]<box[2]<180 and -60<=box[1]<box[3]<=80):raise ValueError("AOI outside product domain")
    tiles=sorted({tile(x,t) for x in (box[0],box[2]) for t in (box[1],box[3])})
    read=legacy_read if y<=2021 else modern_read
    a,tr,parts=read(tiles,box,y,m)
    return {"event_id":z["event_id"],"study":z["study"],"status":"ok",
            "year":y,"month":m,"sha256":hashlib.sha256(a.tobytes()).hexdigest(),
            **assess(a,tr,lat,lon)}

def load_frame(src):
    q=json.loads((src/"frame.json").read_text())
    for n in ("events","pairs"):
        if hashlib.sha256((src/(n+".json")).read_bytes()).hexdigest()!=q[n+"_sha256"]:raise ValueError("Frame changed")
    return q,json.loads((src/"events.json").read_text()),json.loads((src/"pairs.json").read_text())

def run(src,shard,out):
    q,events,pairs=load_frame(src)
    out.mkdir(parents=True,exist_ok=True);results=[]
    for z in events[int(shard)::SHARDS]:
        try:r=process(z)
        except Exception as ex:
            traceback.print_exc();r={"event_id":z["event_id"],"study":z["study"],"status":"error","reason":str(ex)}
        results.append(r)
    write(out/f"events_{shard}.json",results)
    print("FISH_STATION_SHARD "+json.dumps({"shard":shard,"reported":len(results),"success":sum(r["status"]=="ok" for r in results)}),flush=True)

def summarize(src,folder,out):
    q,events,pairs=load_frame(src)
    records=[r for p in sorted(folder.glob("**/events_*.json")) for r in json.loads(p.read_text())]
    if len(records)!=len(events) or {r["event_id"] for r in records}!={z["event_id"] for z in events}:raise ValueError("Incomplete event audit")
    lookup={r["event_id"]:r for r in records};result={"frame":q,"reported":len(records),"success":sum(r["status"]=="ok" for r in records),"studies":{}}
    for st in STUDIES:
        ev=[r for r in records if r["study"]==st];ok=[r for r in ev if r["status"]=="ok"]
        pp=[r for r in pairs if r["study"]==st]
        d={"events":len(ev),"success":len(ok),"exact_class_counts":dict(Counter(str(r["exact_class"]) for r in ok)),
           "candidate_pairs":len(pp),"target_intervals":len({target_key(r) for r in pp}),"radius":{}}
        for rad in (0,30,100,250):
            def supported(r,kind):
                if r["status"]!="ok":return False
                return r["exact_"+kind+"_wet"] if rad==0 else r["radius"][str(rad)][kind+"_wet"]
            good=[r for r in pp if all(supported(lookup[k],"known") for k in r["events"])]
            possible=[r for r in pp if all(supported(lookup[k],"possible") for k in r["events"])]
            d["radius"][str(rad)]={"events_known_water":sum(supported(r,"known") for r in ev),
                 "events_possible_water":sum(supported(r,"possible") for r in ev),
                 "pairs_all_three_known":len(good),"pairs_all_three_possible":len(possible),
                 "target_intervals_any_source_all_three_known":len({target_key(r) for r in good}),
                 "target_intervals_any_source_all_three_possible":len({target_key(r) for r in possible})}
        result["studies"][st]=d
    out.mkdir(parents=True,exist_ok=True);write(out/"station_support_summary.json",result)
    # Frozen list for exact-coordinate graph work; no near-water snapping.
    exact=[r for r in pairs if all(lookup[k]["status"]=="ok" and lookup[k]["exact_known_wet"] for k in r["events"])]
    write(out/"exact_supported_pairs.json",exact)
    print("FISH_STATION_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    tr=(.00025,0,0,0,-.00025,1)
    a=np.ones((30,30),np.uint8)
    lat,lon=1-15.5*.00025,15.5*.00025
    a[15,16]=2
    q=assess(a,tr,lat,lon)
    assert q["exact_class"]==1 and q["radius"]["30"]["known_wet"] and q["closest_known_water_center_m"]>0
    a[15,15]=0
    q=assess(a,tr,lat,lon)
    assert not q["exact_known_wet"] and q["exact_possible_wet"]
    print("Station distance, unknown-water and exact-coordinate tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["prepare","run","summary","test"],required=True)
    p.add_argument("--input",type=Path);p.add_argument("--frame",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard")
    a=p.parse_args()
    if a.mode=="prepare":prepare(a.input,a.out)
    elif a.mode=="run":run(a.frame,a.shard,a.out)
    elif a.mode=="summary":summarize(a.frame,a.input,a.out)
    else:tests()
