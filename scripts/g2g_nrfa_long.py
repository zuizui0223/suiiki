"""Fetch NRFA measurements for the preselected 24 gauge IDs only; retain raw flags."""
import json,hashlib,urllib.request,urllib.parse,time
from pathlib import Path
import pandas as pd
out=Path("observed");out.mkdir(exist_ok=True)
ids=pd.read_csv("grid/gauge_grid.csv").query("chosen").NRFA_Gauging_Station_ID.tolist();assert len(ids)==24
rows=[];receipts=[]
for gid in ids:
    url="https://nrfaapps.ceh.ac.uk/nrfa/ws/time-series?"+urllib.parse.urlencode({"station":gid,"data-type":"gdf","format":"json-object","start-date":"2001-01-01","end-date":"2021-12-31","flags":"true","dates":"true"})
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"suiiki-research NRFA flow audit"}),timeout=60) as r:
            raw=r.read();status=r.status
        (out/f"{gid}.json").write_bytes(raw);v=json.loads(raw)
        assert int(v["station"]["id"])==gid and v["data-type"]["id"]=="gdf" and v["data-type"]["units"]=="m3/s"
        cursor=None;seen=set();rr=[]
        for value in v["data-stream"]:
            if isinstance(value,str):cursor=pd.Timestamp(value);continue
            assert cursor is not None and cursor not in seen
            seen.add(cursor)
            if isinstance(value,list):assert len(value)==2;value,flag=value
            else:flag=""
            assert value is None or isinstance(value,(int,float))
            rr.append({"gauge":gid,"date":cursor.strftime("%Y-%m-%d"),"flow":value,"flag":flag})
            cursor+=pd.Timedelta(days=1)
        rows.extend(rr);receipts.append({"gauge":gid,"status":"OK","http_status":status,"bytes":len(raw),"sha256_observed":hashlib.sha256(raw).hexdigest(),"rows":len(rr),"flags":pd.Series([w["flag"] for w in rr]).value_counts().to_dict()})
    except Exception as e:receipts.append({"gauge":gid,"status":"FAILED","error":repr(e)})
    time.sleep(.25)
pd.DataFrame(rows,columns=["gauge","date","flow","flag"]).to_csv(out/"daily.csv",index=False)
result={"selected":len(ids),"success":sum(v["status"]=="OK" for v in receipts),"receipts":receipts,"acknowledgement":"Data from the UK National River Flow Archive"}
(out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n");print("NRFA_DAILY "+json.dumps(result),flush=True)
