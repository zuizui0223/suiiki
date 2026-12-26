"""Public OS Open Rivers acquisition and GeoPackage schema inventory."""
import hashlib,json,sqlite3,urllib.request,zipfile,shutil
from pathlib import Path
U="https://api.os.uk/downloads/v1/products/OpenRivers/downloads?area=GB&format=GeoPackage&redirect"
p=Path("network");p.mkdir(exist_ok=True);f=p/"open_rivers.zip"
try:
    h=hashlib.sha256();n=0
    with urllib.request.urlopen(urllib.request.Request(U,headers={"User-Agent":"suiiki-research-source-audit/1.0","Accept-Encoding":"identity"}),timeout=90) as r,f.open("wb") as w:
        meta={"http_status":r.status,"last_modified":r.headers.get("Last-Modified"),"content_length":r.headers.get("Content-Length"),"etag":r.headers.get("ETag")}
        while True:
            b=r.read(2**20)
            if not b:break
            n+=len(b)
            if n>500_000_000:raise ValueError("budget")
            w.write(b);h.update(b)
    if meta["content_length"] and int(meta["content_length"])!=n:raise ValueError("length mismatch")
    with zipfile.ZipFile(f) as z:
        if z.testzip() is not None:raise ValueError("CRC")
        gp=[x for x in z.infolist() if x.filename.lower().endswith(".gpkg")]
        if len(gp)!=1 or gp[0].file_size>2_000_000_000:raise ValueError("GeoPackage inventory")
        with z.open(gp[0]) as a,(p/"temp.gpkg").open("wb") as b:shutil.copyfileobj(a,b)
        with sqlite3.connect(p/"temp.gpkg") as db:
            layers=db.execute("select table_name,geometry_type_name,srs_id from gpkg_geometry_columns").fetchall()
            inventory=[]
            for name,geom,srs in layers:
                quoted='"'+name.replace('"','""')+'"'
                inventory.append({"table":name,"geometry":geom,"srs":srs,"rows":db.execute("select count(*) from "+quoted).fetchone()[0],"columns":[x[1] for x in db.execute("pragma table_info("+quoted+")")]})
        (p/"temp.gpkg").unlink()
    result={"url":U,"bytes":n,"sha256_observed":h.hexdigest(),"zip_crc_verified":True,"layers":inventory,"status":"STRUCTURE_VERIFIED",**meta}
except Exception as e:
    f.unlink(missing_ok=True);(p/"temp.gpkg").unlink(missing_ok=True);result={"url":U,"status":"FAILED","error":repr(e)}
(p/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
(p/"ATTRIBUTION.txt").write_text("Contains OS data (c) Crown copyright and database right 2026. Open Government Licence v3.0. https://www.ordnancesurvey.co.uk/products/os-open-rivers\n")
print("NFPD_NETWORK_SOURCE "+json.dumps(result),flush=True)
if result["status"]!="STRUCTURE_VERIFIED":raise SystemExit(2)
