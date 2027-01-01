"""Package frozen manuscript evidence; no model fitting or endpoint selection."""
from pathlib import Path
import csv, hashlib, json, shutil, subprocess, zipfile
from math import isclose

root = Path("submission_nc_bundle")
root.mkdir(exist_ok=False)
tables = root / "tables"
tables.mkdir()
sources = [
    ("S1_frames", "frozen/synthesis/frames.csv"),
    ("S2_fits", "frozen/synthesis/fits.csv"),
    ("S3_effects", "frozen/synthesis/effects.csv"),
    ("S4_transfer", "frozen/synthesis/transfer.csv"),
    ("S5_coverage_effects", "frozen/paper/coverage_effects.csv"),
    ("S6_coverage_transfer", "frozen/paper/coverage_transfer.csv"),
    ("S7_context_effects", "frozen/context/effects.csv"),
    ("S8_context_slopes", "frozen/context/slopes.csv"),
    ("S9_context_transfer", "frozen/context/transfer.csv"),
]
data = {}
for label, path in sources:
    src = Path(path)
    with src.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        assert reader.fieldnames and rows, path
        assert all(None not in row for row in rows), path
    data[label] = rows
    shutil.copyfile(src, tables / (label + ".csv"))

def unique(table, **keys):
    rows = [r for r in data[table] if all(r[k] == v for k,v in keys.items())]
    assert len(rows) == 1, (table, keys, len(rows))
    return rows[0]

def approx(row, field, value, tol):
    assert isclose(float(row[field]), value, rel_tol=0, abs_tol=tol), (field, row, value)

for frame,n,b,e,l,d,db in [("static",361,66,256,105,82,20),("route",206,51,141,65,48,12)]:
    row = unique("S1_frames", frame=frame)
    for key,val in zip(("n","blocks","early","late","disjoint","disjoint_blocks"),(n,b,e,l,d,db)):
        assert int(row[key]) == val, (frame,key,row)
for model,outcome,term,beta,p in [
    ("M3_isolation","locomotion_fdis","continuity",.318,.00447),
    ("M3_isolation","all_fdis","wet3_excess",-.223,.0287),
    ("M3_isolation","local_nnd_ses","wet3_excess",-.265,.00171),
    ("M3i_interaction","red_minus_unique","calendar_excess*graph_far20",-.251,.000300),
]:
    row = unique("S3_effects",frame="static",scope="global",model=model,outcome=outcome,term=term)
    approx(row,"beta",beta,.0006)
    approx(row,"holm_p",p,.0001)
    assert float(row["lo"])*float(row["hi"]) > 0

r = unique("S4_transfer",frame="static",split="early_to_disjoint",model="M3_isolation",reference="M1_amount",outcome="native_richness")
approx(r,"pct_gain",11.85,.02)
assert float(r["lo"]) > 0
r = unique("S6_coverage_transfer",frame="static",mode="without_coverage",split="disjoint",model="M3_isolation",reference="M1_amount",outcome="native_richness")
approx(r,"pct_gain",13.52,.02)
assert float(r["lo"]) > 0
r = unique("S6_coverage_transfer",frame="static",mode="without_coverage",split="disjoint",model="M3_isolation",reference="M2_time",outcome="native_richness")
approx(r,"pct_gain",7.23,.02)
r = unique("S6_coverage_transfer",frame="route",mode="without_coverage",split="disjoint",model="M3_isolation",reference="M2_time",outcome="all_fdis")
approx(r,"pct_gain",6.37,.02)
assert float(r["lo"]) > 0

# Figure 5 simple slopes in the manuscript come from the identical frozen design.
with open("nc_results/source_data/Fig5a_conditional_slopes.csv", newline="", encoding="utf-8") as fp:
    slope_rows=list(csv.DictReader(fp))
assert len(slope_rows)==101
for row,vals in [(slope_rows[0],(0.0,.096,-.220,.413)),(slope_rows[-1],(.745,-.655,-1.034,-.276))]:
    for field,value in zip(("graph_far20","calendar_slope","lo","hi"),vals):
        approx(row,field,value,.001)

figs = root / "figures"
figs.mkdir()
for stem in ["Fig1_temporal_architecture","Fig2_amount_time_isolation","Fig3_response_spectrum","Fig4_temporal_associations","Fig5_network_isolation"]:
    for ext in ("pdf","png","svg"):
        src = Path("nc_results/figures") / (stem+"."+ext)
        b = src.read_bytes()
        assert len(b) > 1000, src
        assert (b.startswith(b"%PDF-") if ext=="pdf" else b.startswith(bytes.fromhex("89504e470d0a1a0a")) if ext=="png" else b"<svg" in b[:4096]), src
        shutil.copyfile(src,figs/src.name)

for path in ["docs/fish_manuscript_v0_2.md","docs/fish_literature_evidence_20261231.md","docs/fish_supplement_v0_2.md","docs/fish_macro_synthesis_20261231.md","docs/fish_nc_positioning_20270101.md","docs/fish_nc_cover_letter_v0_2.md","docs/fish_morph_context_20261231.md"]:
    shutil.copyfile(path,root/Path(path).name)
code = root / "code"
code.mkdir()
# Exact versions used by the two frozen runs, not mutable main copies.
for commit,path in [
    ("a0f463232ccbde4adfd8287c1084eb4d0c6c24db","scripts/fish_macro_synthesis.py"),
    ("a0f463232ccbde4adfd8287c1084eb4d0c6c24db","scripts/fish_habitat_amount.py"),
    ("a0f463232ccbde4adfd8287c1084eb4d0c6c24db",".github/workflows/fish-macro-synthesis.yml"),
    ("3ab743faea6ae36fb43218d11c7063457d166e6d","scripts/fish_macro_paper.py"),
    ("3ab743faea6ae36fb43218d11c7063457d166e6d",".github/workflows/fish-macro-paper.yml"),
    ("982f0a32e97a8c66bdbf862ef45aa25485e31836","scripts/fish_morph_context.py"),
    ("982f0a32e97a8c66bdbf862ef45aa25485e31836",".github/workflows/fish-morph-context.yml"),
]:
    (code/Path(path).name).write_bytes(subprocess.check_output(["git","show",commit+":"+path]))
shutil.copyfile(__file__, code/Path(__file__).name)
shutil.copyfile("scripts/fish_nc_figures.py",code/"fish_nc_figures.py")
shutil.copytree("nc_results/source_data",root/"figure_source_data")
shutil.copyfile("nc_results/figure_receipt.json",root/"figure_receipt.json")
receipt = {
    "analysis_run":52948705297,"analysis_artifact":18321674190,
    "paper_run":52950437219,"paper_artifact":18324071082,
    "context_run":52946463788,"context_artifact":18321872542,
    "upstream_artifacts":[18314357470,18293827791,18319029596],
    "table_rows":{k:len(v) for k,v in data.items()},
    "figure_sets":5,"figure_files":15,"scope_note":"361-basin manuscript, no independent eDNA analysis; secondary route/context results retained in SI", "checks":"all passed", "new_biological_models":0,"frozen_ols_reconstructions_for_visualization":5,
    "scope":"Derived frozen estimates and newly rendered figures. Frozen OLS reconstructed for visualization only; no new biological models. Not a permanent repository.",
}
(root/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
entries=[]
for p in sorted(root.rglob("*")):
    if p.is_file():
        entries.append(hashlib.sha256(p.read_bytes()).hexdigest()+"  "+p.relative_to(root).as_posix())
(root/"SHA256SUMS").write_text("\n".join(entries)+"\n")
with zipfile.ZipFile("suiiki_fish_submission_v0_2.zip","w",compression=zipfile.ZIP_DEFLATED) as z:
    for p in sorted(root.rglob("*")):
        if p.is_file():
            z.write(p,p.relative_to(root))
with zipfile.ZipFile("suiiki_fish_submission_v0_2.zip") as z:
    assert z.testzip() is None
    for entry in entries:
        sha,name=entry.split("  ",1)
        assert hashlib.sha256(z.read(name)).hexdigest()==sha
print("SUBMISSION_RECEIPT "+json.dumps(receipt),flush=True)
