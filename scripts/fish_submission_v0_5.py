"""Create v0.5 from hash-verified v0.4, preserving all figures and data."""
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
old_stems={"fish_manuscript_v0_4","fish_supplement_v0_4","fish_nc_cover_letter_v0_4","fish_references_v0_4","fish_submission_checklist_v0_4","fish_editorial_positioning_v0_4"}
with zipfile.ZipFile(a.input) as z:
    inventory={path:digest for digest,path in (line.split("  ",1) for line in z.read("SHA256SUMS").decode().splitlines())}
    assert set(inventory)==set(z.namelist())-{"SHA256SUMS"}
    for path,digest in inventory.items():
        content=z.read(path)
        assert sha(content)==digest,path
        if Path(path).stem in old_stems or path=="receipt.json":continue
        target=root/path
        assert not target.exists(),target
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(content)
    previous=json.loads(z.read("figure_receipt.json"))
    receipt=json.loads(z.read("receipt.json"))
    prior=z.read("fish_manuscript_v0_4.md").decode()
    prior_si=z.read("fish_supplement_v0_4.md").decode()
for item in previous["files"]:
    assert sha((root/"figures"/item["name"]).read_bytes())==item["sha256"]
files=["fish_manuscript_v0_5.md","fish_supplement_v0_5.md","fish_nc_cover_letter_v0_5.md","fish_references_v0_5.json","fish_submission_checklist_v0_5.md","fish_objective_evaluation_v0_5.md"]
for file in files:
    shutil.copyfile(Path("docs")/file,root/file)
current=(root/files[0]).read_text()
def section(txt,start,end):
    return txt.split(start,1)[1].split(end,1)[0]
def strip_cites(txt):
    return re.sub(r"\[\d+(?:, \d+)*\]", "[cite]", txt)
def numeric(txt):
    return re.findall(r"(?<![A-Za-z])[-+]?\d+(?:\.\d+)?",txt)
added="The direct locomotion-minus-feeding contrast was positive (beta = 0.377, 95% CI 0.144–0.609, Holm-adjusted P = 0.017; Supplementary Table S3), establishing a difference between these morphological dimensions on the standardized response scale. "
assert section(prior,"## Results","## Discussion")==section(current,"## Results","## Discussion").replace(added,"")
# Audited added statistics against the immutable S3 table.
import csv
with (root/"tables"/"S3_effects.csv").open() as ff:
    rows=[r for r in csv.DictReader(ff) if (r["frame"],r["scope"],r["model"],r["outcome"],r["term"])==("static","global","M3_isolation","loco_minus_feeding","continuity")]
assert len(rows)==1 and int(rows[0]["n"])==361
r=rows[0]
assert [round(float(r[k]),3) for k in ("beta","lo","hi","holm_p")]==[.377,.144,.609,.017]
assert strip_cites(section(prior,"## Methods","## References"))==strip_cites(section(current,"## Methods","## References")).replace("Richness-minus-locomotion FDis and locomotion-minus-feeding FDis are similarly differences", "Richness-minus-locomotion FDis is similarly a difference")
assert prior.split("## Figure legends",1)[1]==current.split("## Figure legends",1)[1]
assert (root/files[1]).read_text()==prior_si.replace(prior.splitlines()[0][2:],current.splitlines()[0][2:]).replace("v0.4","v0.5")
ref=json.loads((root/files[3]).read_text())
cited=[]
for group in re.findall(r"\[(\d+(?:, \d+)*)\]",current.split("## References",1)[0]):
    for n in map(int,group.split(", ")):
        if n not in cited:cited.append(n)
assert cited==list(range(1,len(ref)+1))==[x["number"] for x in ref]
assert len(ref)==33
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
        subprocess.run([a.soffice,"-env:UserInstallation=file:///tmp/suiiki_v05_lo","--headless","--convert-to","pdf","--outdir",str(root),str(root/(stem+".docx"))],check=True,timeout=120)
        assert (root/(stem+".pdf")).read_bytes().startswith(b"%PDF-")
for stem,main in [("fish_manuscript_v0_5",True),("fish_supplement_v0_5",False),("fish_nc_cover_letter_v0_5",False)]:
    export(stem,main)
receipt.update({"manuscript":"v0.5","parent_run":53088811107,"parent_artifact":18380543348,"v0.4_hashes_verified":len(inventory),"unchanged_evidence_files":len(frozen_files),"new_biological_models":0,"references":len(ref),"original_results_unchanged_plus_verified_S3_contrast":True,"results_numeric_tokens_unchanged":False,"methods_unchanged_except_reference_numbers":False,"methods_only_citations_and_contrast_definition":True,"figure_legends_unchanged":True,"pdf_export":not a.docx_only})
(root/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
(root/"SHA256SUMS").write_text("\n".join(sha(path.read_bytes())+"  "+path.relative_to(root).as_posix() for path in sorted(root.rglob("*")) if path.is_file())+"\n")
out=root.parent/"suiiki_fish_submission_v0_5.zip"
with zipfile.ZipFile(out,"w",zipfile.ZIP_DEFLATED) as z:
    for path in sorted(root.rglob("*")):
        if path.is_file():z.write(path,path.relative_to(root))
print(f"Verified {len(inventory)} frozen files; 5 figures, 9 supplementary tables; created {out}")
