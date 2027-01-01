"""Create v0.8 from hash-verified v0.7, preserving all figures and data."""
from pathlib import Path
import argparse, hashlib, json, re, shutil, subprocess, zipfile
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from PIL import Image

p=argparse.ArgumentParser()
p.add_argument("--input",type=Path,required=True)
p.add_argument("--output",type=Path,required=True)
p.add_argument("--soffice",default="libreoffice")
p.add_argument("--docx-only",action="store_true")
a=p.parse_args()
root=a.output.resolve()
root.mkdir(parents=True,exist_ok=False)
def sha(b):return hashlib.sha256(b).hexdigest()
old_stems={"fish_manuscript_v0_7","fish_supplement_v0_7","fish_nc_cover_letter_v0_7","fish_references_v0_7","fish_submission_checklist_v0_7","fish_objective_evaluation_v0_7","fish_nc_reporting_worksheet_v0_7","fish_nc_submission_uploads_v0_7"}
with zipfile.ZipFile(a.input) as z:
    inventory={path:digest for digest,path in (line.split("  ",1) for line in z.read("SHA256SUMS").decode().splitlines())}
    assert set(inventory)==set(z.namelist())-{"SHA256SUMS"}
    for path,digest in inventory.items():
        content=z.read(path)
        assert sha(content)==digest,path
        if Path(path).stem in old_stems or path=="receipt.json" or path.startswith("initial_submission/"):continue
        target=root/path
        assert not target.exists(),target
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(content)
    previous=json.loads(z.read("figure_receipt.json"))
    receipt=json.loads(z.read("receipt.json"))
    prior=z.read("fish_manuscript_v0_7.md").decode()
    prior_si=z.read("fish_supplement_v0_7.md").decode()
    oldref=json.loads(z.read("fish_references_v0_7.json"))
for item in previous["files"]:
    assert sha((root/"figures"/item["name"]).read_bytes())==item["sha256"]
files=["fish_manuscript_v0_8.md","fish_supplement_v0_8.md","fish_nc_cover_letter_v0_8.md","fish_references_v0_8.json","fish_submission_checklist_v0_8.md","fish_objective_evaluation_v0_8.md","fish_nc_reporting_worksheet_v0_8.md","fish_nc_submission_uploads_v0_8.md"]
for file in files:
    shutil.copyfile(Path("docs")/file,root/file)
current=(root/files[0]).read_text()
def section(txt,start,end):
    return txt.split(start,1)[1].split(end,1)[0]
def strip_cites(txt):
    return re.sub(r"\[\d+(?:, \d+)*\]", "[cite]", txt)
def numeric(txt):
    return re.findall(r"(?<![A-Za-z])[-+]?\d+(?:\.\d+)?",txt)
# The ecological Results, Methods and five figure legends are fixed.
assert section(prior,"## Results","## Discussion")==section(current,"## Results","## Discussion")
assert strip_cites(section(prior,"## Methods","## Data availability"))==strip_cites(section(current,"## Methods","## Data availability"))
assert section(prior,"## Data availability","## References")==section(current,"## Data availability","## References")
assert section(prior,"## Acknowledgements","## Figure legends")==section(current,"## Acknowledgements","## Figure legends")
assert prior.split("## Figure legends",1)[1]==current.split("## Figure legends",1)[1]
assert (root/files[1]).read_text()==prior_si.replace(prior.splitlines()[0][2:],current.splitlines()[0][2:]).replace("v0.7","v0.8")
ref=json.loads((root/files[3]).read_text())
cited=[]
for group in re.findall(r"\[(\d+(?:, \d+)*)\]",current.split("## References",1)[0]):
    for n in map(int,group.split(", ")):
        if n not in cited:cited.append(n)
assert cited==list(range(1,len(ref)+1))==[x["number"] for x in ref]
assert len(ref)==35
old_doi={x["doi"] for x in oldref}; new_doi={x["doi"] for x in ref}
assert new_doi-old_doi=={"10.1111/ecog.05697","10.1111/geb.13455"} and old_doi<=new_doi
# Methods reference remapping must retain exact original DOI identities.
def cited_doi(txt,ledger):
    lookup={x["number"]:x["doi"] for x in ledger}
    return [sorted(lookup[int(n)] for n in group.split(", ")) for group in re.findall(r"\[(\d+(?:, \d+)*)\]",txt)]
assert cited_doi(section(prior,"## Methods","## Data availability"),oldref)==cited_doi(section(current,"## Methods","## Data availability"),ref)
assert 120<=len(section(current,"## Abstract","## Introduction").split())<=160
frozen_files=[path for path in inventory if path.startswith(("figures/","figure_source_data/","tables/"))]
assert len(list((root/"tables").glob("*.csv")))==9
assert all(sha((root/path).read_bytes())==inventory[path] for path in frozen_files)
shutil.copyfile(__file__,root/"code"/Path(__file__).name)
def markdown_inline(par,txt):
    for frag in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|\[\d+(?:, \d+)*\])",txt):
        if not frag:continue
        if frag.startswith("**") and frag.endswith("**"):
            par.add_run(frag[2:-2]).bold=True
        elif frag.startswith("*") and frag.endswith("*"):
            par.add_run(frag[1:-1]).italic=True
        elif re.fullmatch(r"\[\d+(?:, \d+)*\]",frag):
            run=par.add_run(frag[1:-1]); run.font.superscript=True
        else:par.add_run(frag)
def setup():
    d=Document()
    sec=d.sections[0]
    sec.page_width=Inches(8.5);sec.page_height=Inches(11)
    sec.top_margin=sec.bottom_margin=Inches(.8)
    sec.left_margin=sec.right_margin=Inches(.85)
    st=d.styles["Normal"];st.font.name="Times New Roman";st.font.size=Pt(11)
    st.paragraph_format.space_after=Pt(6);st.paragraph_format.line_spacing=1.15
    for name,size in [("Title",19),("Heading 1",14),("Heading 2",12)]:
        st=d.styles[name];st.font.name="Times New Roman";st.font.size=Pt(size)
        st.font.color.rgb=RGBColor.from_string("000000")
        st.font.bold=True
        st.paragraph_format.space_before=Pt(10);st.paragraph_format.space_after=Pt(5)
    footer=sec.footer.paragraphs[0];footer.alignment=2
    field=OxmlElement("w:fldSimple");field.set(qn("w:instr"),"PAGE");footer._p.append(field)
    return d
def add_tbl(d,lines):
    rows=[[x.strip() for x in l.strip().strip("|").split("|")] for l in lines]
    rows=[r for r in rows if not all(re.fullmatch(r"[:-]+",x) for x in r)]
    n=len(rows[0]);assert all(len(r)==n for r in rows)
    tb=d.add_table(rows=0,cols=n);tb.style="Light Shading Accent 1";tb.autofit=False
    if n==2: widths=[1.45,5.35]
    elif n==3:widths=[.65,3.6,2.55]
    elif n>=5:widths=[1.55]+[(6.8-1.55)/(n-1)]*(n-1)
    else:widths=[6.8/n]*n
    for c,w in zip(tb.columns,widths):c.width=Inches(w)
    for i,row in enumerate(rows):
        tr=tb.add_row()
        prop=tr._tr.get_or_add_trPr()
        prop.append(OxmlElement("w:cantSplit"))
        if i==0:prop.append(OxmlElement("w:tblHeader"))
        for cell,val,w in zip(tr.cells,row,widths):
            cell.width=Inches(w)
            pr=cell.paragraphs[0];pr.paragraph_format.space_after=Pt(3);pr.paragraph_format.space_before=Pt(2)
            rr=pr.add_run(val);rr.font.name="Times New Roman";rr.font.size=Pt(9 if n>=5 else 10);rr.bold=i==0
    d.add_paragraph().paragraph_format.space_after=Pt(1)
def export(stem,main=False):
    d=setup();lines=(root/(stem+".md")).read_text().splitlines()
    i=0; figures=False; references=False
    while i<len(lines):
        line=lines[i];i+=1
        if not line.strip():continue
        if line.startswith("|"):
            table=[line]
            while i<len(lines) and lines[i].startswith("|"):
                table.append(lines[i]);i+=1
            add_tbl(d,table);continue
        if line.startswith("# "):
            d.add_paragraph(line[2:],style="Title")
            if main:
                pr=d.add_paragraph("[Authors, affiliations and corresponding author details to be confirmed]")
                pr.runs[0].italic=True
        elif line.startswith("## "):
            if main and line=="## Figure legends":
                figures=True;continue
            d.add_heading(line[3:],level=1)
            references=line=="## References"
        elif line.startswith("### "): d.add_heading(line[4:],level=2)
        elif figures:
            m=re.match(r"\*\*Fig\. (\d) \|",line);assert m,line
            d.add_page_break()
            path=next((root/"figures").glob("Fig"+m[1]+"_*.png"))
            with Image.open(path) as im:w,h=im.size
            width=min(6.75,6.6*w/h)
            pr=d.add_paragraph();pr.alignment=1;pr.add_run().add_picture(str(path),width=Inches(width))
            pr=d.add_paragraph();pr.paragraph_format.line_spacing=1.0;markdown_inline(pr,line)
            for rr in pr.runs:rr.font.size=Pt(10)
        else:
            pr=d.add_paragraph();markdown_inline(pr,line)
            if references:
                pr.paragraph_format.space_after=Pt(3);pr.paragraph_format.line_spacing=1.05
                for rr in pr.runs:rr.font.size=Pt(10)
    d.save(root/(stem+".docx"))
    assert len(Document(root/(stem+".docx")).paragraphs)>5
    if not a.docx_only:
        subprocess.run([a.soffice,"-env:UserInstallation=file:///tmp/suiiki_v08_lo","--headless","--convert-to","pdf","--outdir",str(root),str(root/(stem+".docx"))],check=True,timeout=120)
        assert (root/(stem+".pdf")).read_bytes().startswith(b"%PDF-")
for stem,main in [("fish_manuscript_v0_8",True),("fish_supplement_v0_8",False),("fish_nc_cover_letter_v0_8",False)]:
    export(stem,main)
# Standalone upload files retain the exact earlier figure and table bytes.
uploads=root/"initial_submission"
uploads.mkdir()
for stem,outputstem in [("fish_manuscript_v0_8","Manuscript_v0_8"),("fish_supplement_v0_8","Supplementary_Information_v0_8"),("fish_nc_cover_letter_v0_8","Cover_letter_v0_8")]:
    for ext in (".docx",".pdf"):
        if (root/(stem+ext)).exists():shutil.copyfile(root/(stem+ext),uploads/(outputstem+ext))
shutil.copyfile(root/"fish_nc_reporting_worksheet_v0_8.md",uploads/"Reporting_summary_worksheet_v0_8.md")
shutil.copyfile(root/"fish_nc_submission_uploads_v0_8.md",uploads/"Upload_guide_v0_8.md")
def standalone(folder,filename,expected,readme):
    paths=sorted((root/folder).glob("*.csv"))
    assert len(paths)==expected
    with zipfile.ZipFile(uploads/filename,"w",zipfile.ZIP_DEFLATED) as zz:
        zz.writestr("README.txt",readme+"\n"+"\n".join(f.name for f in paths)+"\n")
        zz.writestr("SHA256SUMS","\n".join(sha(f.read_bytes())+"  "+f.name for f in paths)+"\n")
        for f in paths:zz.write(f,f.name)
    with zipfile.ZipFile(uploads/filename) as zz:
        assert all(sha(zz.read(f.name))==sha(f.read_bytes()) for f in paths)
standalone("figure_source_data","Source_Data_v0_8.zip",10,"Source data for all panels of Figs. 1–5. Fig1a is schematic; Fig1bc identifies mapped basins, Fig3/Fig4b contain plotted residual coordinates, Fig4a slope/interval/rug support, and Fig2/Fig5 contain plotted numerical estimates. Files retain exact frozen units, identifiers and column headers. See figure legends for interpretation.")
standalone("tables","Supplementary_Tables_v0_8.zip",9,"Supplementary Tables S1–S9. See Supplementary Information for the table index. CSVs are unchanged from v0.7; all estimates, not only significant results, are retained.")
assert (uploads/"Manuscript_v0_8.docx").stat().st_size<30_000_000
if not a.docx_only: assert (uploads/"Manuscript_v0_8.pdf").stat().st_size<30_000_000
receipt.update({"manuscript":"v0.8","parent_run":53108282627,"parent_artifact":18388828741,"v0.7_hashes_verified":len(inventory),"unchanged_evidence_files":len(frozen_files),"new_biological_models":0,"references":len(ref),"v0_8_changes":"editorial framing, scale-explicit ecological discussion, two verified primary references; results and figures fixed","v0_8_scientific_results_unchanged":True,"v0_8_results_numeric_tokens_unchanged":True,"figure_legends_unchanged":True,"initial_submission_docx_bytes":(uploads/"Manuscript_v0_8.docx").stat().st_size,"separate_source_csvs":10,"supplementary_tables":9,"pdf_export":not a.docx_only})
(root/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
(root/"SHA256SUMS").write_text("\n".join(sha(path.read_bytes())+"  "+path.relative_to(root).as_posix() for path in sorted(root.rglob("*")) if path.is_file())+"\n")
out=root.parent/"suiiki_fish_submission_v0_8.zip"
with zipfile.ZipFile(out,"w",zipfile.ZIP_DEFLATED) as z:
    for path in sorted(root.rglob("*")):
        if path.is_file():z.write(path,path.relative_to(root))
print(f"Verified {len(inventory)} frozen files; 5 figures, 9 supplementary tables; created {out}")
