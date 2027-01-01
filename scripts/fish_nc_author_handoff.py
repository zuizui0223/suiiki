"""Combine two verified v0.8 artifacts without changing scientific contents."""
import argparse, csv, hashlib, io, json, shutil, zipfile
from pathlib import Path, PurePosixPath

ROWS={"S1_frames.csv":2,"S2_fits.csv":546,"S3_effects.csv":14238,"S4_transfer.csv":1246,
      "S5_coverage_effects.csv":1170,"S6_coverage_transfer.csv":432,"S7_context_effects.csv":48,
      "S8_context_slopes.csv":144,"S9_context_transfer.csv":57}
DENY={"bio1","bio4","bio12","bio15","low_precip"}
def sha(b): return hashlib.sha256(b).hexdigest()
def unpack(path, dest):
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert len(z.namelist()) == len(set(z.namelist()))
        for n in z.namelist():
            p=PurePosixPath(n)
            assert not p.is_absolute() and ".." not in p.parts
        z.extractall(dest)
def verify(root):
    m={}
    for line in (root/"SHA256SUMS").read_text().splitlines():
        h,n=line.split("  ",1)
        assert n not in m and len(h)==64
        m[n]=h
    actual={p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}-{"SHA256SUMS"}
    assert set(m)==actual,(root,actual-set(m),set(m)-actual)
    assert all(sha((root/n).read_bytes())==h for n,h in m.items())
    return len(m)
def headers_and_count(path):
    with path.open(newline="",encoding="utf-8") as f:
        reader=csv.reader(f)
        header=next(reader)
        return header,sum(1 for _ in reader)
def nested(path, expected):
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
        assert set(z.namelist())==set(expected)|{"SHA256SUMS","README.txt"}
        for n,b in expected.items(): assert z.read(n)==b,n
        for line in z.read("SHA256SUMS").decode().splitlines():
            h,n=line.split("  ",1)
            assert sha(z.read(n))==h
def main(a):
    out=a.output
    out.mkdir(parents=True,exist_ok=False)
    s=out/"submission"; k=out/"reproduction"; v=out/"verification"
    v.mkdir()
    unpack(a.manuscript,s); unpack(a.kit,k)
    ms_count=verify(s); kit_count=verify(k)
    receipt=json.loads((s/"receipt.json").read_text())
    assert receipt["manuscript"]=="v0.8" and receipt["v0_8_scientific_results_unchanged"]
    assert receipt["figure_sets"]==5 and receipt["references"]==35
    assert receipt["table_rows"]=={n.removesuffix(".csv"):c for n,c in ROWS.items()}
    report=json.loads((a.audit/"model_replay_receipt.json").read_text())
    climate=json.loads((a.audit/"climate_source_receipt.json").read_text())
    rights=json.loads((a.audit/"figshare_rights_receipt.json").read_text())
    assert report["status"]==climate["status"]=="passed"
    assert report["total_table_rows"]==sum(ROWS.values())==17883
    assert set(report["tables"])==set(ROWS)
    assert all(report["tables"][n]["rows"]==c and report["tables"][n]["max_abs_delta"]<2e-9 for n,c in ROWS.items())
    assert report["climate_reconstitution_comparison"]["rows"]==361 and climate["basins"]==361
    assert report["climate_reconstitution_comparison"]["max_abs_delta"]<2e-9
    assert any(r["article"]==5245072 and r["license"]["name"]=="CC0" and r["pinned_file_verified"] for r in rights["source_metadata"])
    d= k/"data"
    assert set(p.name for p in d.iterdir())=={"basin_model_inputs.csv","early_reference_membership.csv","context_pool_packing.csv"}
    for n,c in [("basin_model_inputs.csv",361),("early_reference_membership.csv",256),("context_pool_packing.csv",359)]:
        hdr,nrows=headers_and_count(d/n)
        assert nrows==c and not DENY.intersection(hdr)
        if n=="basin_model_inputs.csv": assert len(hdr)==46
    shared={}
    for folder,count in [("figure_source_data",10),("tables",9)]:
        data={p.name:p.read_bytes() for p in (s/folder).glob("*.csv")}
        assert len(data)==count and set(data)=={p.name for p in (k/folder).glob("*.csv")}
        for n,b in data.items():
            assert b==(k/folder/n).read_bytes(),n
            if folder=="tables": assert headers_and_count(s/folder/n)[1]==ROWS[n]
        shared[folder]=data
    initial=s/"initial_submission"
    nested(initial/"Source_Data_v0_8.zip",shared["figure_source_data"])
    nested(initial/"Supplementary_Tables_v0_8.zip",shared["tables"])
    assert len(list((s/"figures").glob("*.pdf")))==5
    for title in ["Manuscript","Supplementary_Information","Cover_letter"]:
        with zipfile.ZipFile(initial/f"{title}_v0_8.docx") as z:
            assert z.testzip() is None and "word/document.xml" in z.namelist()
        assert (initial/f"{title}_v0_8.pdf").read_bytes().startswith(b"%PDF")
    assert (initial/"Manuscript_v0_8.docx").stat().st_size<30_000_000
    for name in ["model_replay_receipt.json","climate_source_receipt.json","figshare_rights_receipt.json"]:
        shutil.copy2(a.audit/name,v/name)
    shutil.copy2(a.receipt,v/"prior_verification.json")
    shutil.copy2(a.handoff,out/"START_HERE.md")
    result={"status":"passed","manuscript":"v0.8","original_submission_run":53112704796,
            "original_reproduction_run":53136299615,"manuscript_sha256":sha(a.manuscript.read_bytes()),
            "reproduction_sha256":sha(a.kit.read_bytes()),"manuscript_inventory_files":ms_count,
            "reproduction_inventory_files":kit_count,"byte_identical_cross_package_csvs":19,
            "nested_upload_archives_verified":2,"basins":361,"figure_sets":5,"table_rows":sum(ROWS.values()),
            "climate_raw_or_joined_input_exported":False,"new_biological_models":0,
            "public_deposit":False,"journal_submission":False,
            "scope":"Archive integrity and cross-package equality; previous model replay receipts checked, not a new biological or numerical replay."}
    (v/"handoff_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    (out/"SHA256SUMS").write_text("".join(f"{sha(p.read_bytes())}  {p.relative_to(out).as_posix()}\n" for p in sorted(out.rglob("*")) if p.is_file() and p!=out/"SHA256SUMS"))
    verify(out)
    with zipfile.ZipFile(a.archive,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob("*")):
            if p.is_file(): z.write(p,p.relative_to(out))
    with zipfile.ZipFile(a.archive) as z: assert z.testzip() is None
    print("HANDOFF_VERIFIED",json.dumps(result),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for opt in ["manuscript","kit","audit","receipt","handoff","output","archive"]:
        p.add_argument("--"+opt,required=True,type=Path)
    main(p.parse_args())
