"""Build and replay a minimal, climate-free model-input kit for manuscript v0.8.

Public deposition is NOT performed. Numerical checks use the existing frozen
analytical frame and same archived models; this is not biological replication.
"""
import argparse, hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

BASE=["log_area","abs_lat","bio1","bio4","bio15","log_river_density",
      "stable_snap_coverage","dynamic_snap_coverage","low_precip","coverage",
      "observed_fraction","within_pixel_variance","variable_draw_share","dry6_null",
      "wet3_null","interannual_variance","mean_amount","mean_fraction"]
TIME=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
SPACE=["straight_far20","graph_far20"]
ROUTE=["path_wet_fraction","distance","static_path_access","log_gate_routes",
       "gate_observed_share","dynamic_wet_rate","expected_opportunity","gate_excess"]
Y=["richness","native_richness","all_fdis","locomotion_fdis","feeding_fdis","all_ses",
   "locomotion_ses","feeding_ses","local_nnd_ses","red_ses","unique_ses"]
CLIMATE=["bio1","bio4","bio12","bio15","low_precip"]
ID=["basin","region","block","basin_lon","basin_lat"]
COLS=ID+[k for k in BASE if k not in CLIMATE]+TIME+SPACE+ROUTE+Y+["log_native_species"]
CORE=["fish_habitat_amount.py","fish_macro_synthesis.py","fish_macro_paper.py","fish_morph_context.py"]
PINS="""numpy==2.2.6
pandas==2.2.3
scipy==1.15.3
statsmodels==0.14.4
scikit-learn==1.6.1
matplotlib==3.10.3
basemap==2.0.0
requests==2.32.3
geopandas==1.0.1
rasterio==1.4.3
"""
TABLES=[
 ("S1_frames.csv","synthesis_results/frames.csv",["frame"],["n","blocks","early","late","disjoint","disjoint_blocks"]),
 ("S2_fits.csv","synthesis_results/fits.csv",["frame","scope","model","outcome"],["n","blocks","r2","adj_r2","parameters"]),
 ("S3_effects.csv","synthesis_results/effects.csv",["frame","scope","model","outcome","term"],["n","beta","lo","hi","p","holm_p"]),
 ("S4_transfer.csv","synthesis_results/transfer.csv",["frame","split","model","reference","outcome"],["n","blocks","mse_base","mse_model","gain","pct_gain","lo","hi"]),
 ("S5_coverage_effects.csv","paper_results/coverage_effects.csv",["frame","mode","model","outcome","term"],["beta","lo","hi","p","holm_p"]),
 ("S6_coverage_transfer.csv","paper_results/coverage_transfer.csv",["frame","mode","split","model","reference","outcome"],["blocks","gain","pct_gain","lo","hi"]),
 ("S7_context_effects.csv","context_results/effects.csv",["endpoint","moderator","scope"],["n","blocks","beta","lo","hi","p","r2","holm_p"]),
 ("S8_context_slopes.csv","context_results/slopes.csv",["endpoint","moderator","scope","level"],["beta","lo","hi"]),
 ("S9_context_transfer.csv","context_results/transfer.csv",["endpoint","moderator","scope"],["n","blocks","mse_base","mse_moderated","gain","lo","hi"]),
]

def sha(content): return hashlib.sha256(content).hexdigest()

def dump(path,value):
    path.write_text(json.dumps(value,indent=2,ensure_ascii=False)+"\n")

def compare(actual,expected,keys,values,label):
    assert not actual.duplicated(keys).any() and not expected.duplicated(keys).any(), label
    a=actual.set_index(keys).sort_index(); e=expected.set_index(keys).sort_index()
    assert a.index.equals(e.index),(label,"key mismatch",len(a),len(e),list(a.index.difference(e.index))[:3],list(e.index.difference(a.index))[:3])
    delta=0.
    for k in values:
        x=a[k].to_numpy(dtype=float);y=e[k].to_numpy(dtype=float)
        assert np.allclose(x,y,atol=2e-9,rtol=1e-8,equal_nan=True),(label,k,np.nanmax(abs(x-y)))
        ok=np.isfinite(x-y)
        if ok.any():delta=max(delta,float(abs(x-y)[ok].max()))
    if label=="S1_frames.csv":
        import ast
        assert [ast.literal_eval(x) for x in a.regions]==[ast.literal_eval(x) for x in e.regions]
    return {"rows":len(a),"max_abs_delta":delta}

def verify(root):
    entries={name:digest for digest,name in (line.split("  ",1) for line in (root/"SHA256SUMS").read_text().splitlines())}
    files={p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}-{"SHA256SUMS"}
    # Python import cache can exist after a local replay; never archive it.
    files={p for p in files if "__pycache__" not in p}
    assert set(entries)==files
    assert all(sha((root/p).read_bytes())==v for p,v in entries.items())
    return entries

def build(a):
    root=a.output.resolve();root.mkdir(parents=True,exist_ok=False)
    for folder in ["data","tables","figure_source_data","code","provenance"]:
        (root/folder).mkdir()
    panel=pd.read_csv(a.panel)
    static=panel[panel.frame.eq("static")].copy().reset_index(drop=True)
    route=panel[panel.frame.eq("route")].copy().reset_index(drop=True)
    early=pd.read_csv(a.early)
    context=pd.read_csv(a.context)
    assert static.basin.is_unique and route.basin.is_unique and context.basin.is_unique
    assert (len(static),len(route),len(context))==(361,206,359)
    route_mask=np.isfinite(static[BASE+TIME+SPACE+ROUTE+Y]).all(axis=1)
    assert static.loc[route_mask,"basin"].tolist()==route.basin.tolist()
    assert np.allclose(static.loc[route_mask,BASE+TIME+SPACE+ROUTE+Y],route[BASE+TIME+SPACE+ROUTE+Y],atol=2e-12,rtol=1e-10)
    e=static.loc[static.basin.isin(early.basin),["basin","block"]]
    assert len(e)==256
    # Use only the needed reference membership. Verify no external early block
    # changes the disjoint definition for the actual panel.
    for d in [static,route]:
        assert d[~d.basin.isin(early.basin)&~d.block.isin(early.block)].basin.tolist()==d[~d.basin.isin(e.basin)&~d.block.isin(e.block)].basin.tolist()
    assert len(static[~static.basin.isin(e.basin)&~static.block.isin(e.block)])==82
    assert len(route[~route.basin.isin(e.basin)&~route.block.isin(e.block)])==48
    paired=static.set_index("basin").loc[context.basin]
    cx=list(dict.fromkeys(BASE+TIME+SPACE+["local_nnd_ses","richness","locomotion_fdis","red_ses","unique_ses"]))
    assert np.allclose(paired[cx],context[cx],atol=2e-12,rtol=1e-10)
    assert context.basin.isin(e.basin).equals(context.early)
    assert (~context.early&~context.block.isin(e.block)).equals(context.disjoint)
    # Whitelist columns: no climate columns, climate grid-cell counts, raw
    # species data, unrelated trait variables or unused source features.
    assert len(COLS)==len(set(COLS)) and not set(COLS)&set(CLIMATE)
    static[COLS].to_csv(root/"data/basin_model_inputs.csv",index=False)
    e.to_csv(root/"data/early_reference_membership.csv",index=False)
    context[["basin","pool_packing"]].to_csv(root/"data/context_pool_packing.csv",index=False)
    with zipfile.ZipFile(a.submission) as z:
        inv={name:digest for digest,name in (line.split("  ",1) for line in z.read("SHA256SUMS").decode().splitlines())}
        for name,digest in inv.items():assert sha(z.read(name))==digest,name
        for name in inv:
            if name.startswith(("tables/","figure_source_data/")):
                assert name.endswith(".csv")
                (root/name).write_bytes(z.read(name))
        for name in CORE+["fish_nc_figures.py"]:
            target="code/"+name
            (root/target).write_bytes(z.read(target))
    for path in [Path(__file__),Path(__file__).with_name("fish_nc_climate_restore.py")]:
        shutil.copyfile(path,root/"code"/path.name)
    shutil.copyfile(a.climate_receipt,root/"provenance/worldclim_original.json")
    shutil.copyfile(a.rights,root/"DATA_RIGHTS.md")
    shutil.copyfile(a.dictionary,root/"DATA_DICTIONARY.md")
    shutil.copyfile(a.readme,root/"README.md")
    (root/"requirements.txt").write_text(PINS)
    original_climate=json.loads(a.climate_receipt.read_text())
    assert original_climate["sha256"]=="00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf"
    meta={"schema":"suiiki-minimum-model-input-v1","manuscript":"v0.8","static_basins":361,"static_blocks":66,"route_basins":206,"context_basins":359,"early_static":256,"disjoint_static":82,"disjoint_route":48,"columns":COLS,"climate_fields_excluded":CLIMATE,
          "source_runs":{"synthesis":52948705297,"early":52878905405,"context":52946463788,"climate":52453879845,"submission":53112704796},
          "source_artifacts":{"synthesis":18321674190,"early":18293827791,"context":18321872542,"climate":18116642553,"submission":18390459932},
          "source_SHA256":{"submission_zip":sha(a.submission.read_bytes()),"synthesis_panel":sha(a.panel.read_bytes()),"early_panel":sha(a.early.read_bytes()),"context_panel":sha(a.context.read_bytes())},
          "scientific_results_changed":False,"public_deposit":False}
    dump(root/"provenance/input_manifest.json",meta)
    (root/"SHA256SUMS").write_text("".join(sha(p.read_bytes())+"  "+p.relative_to(root).as_posix()+"\n" for p in sorted(root.rglob("*")) if p.is_file()))
    verify(root)
    print("KIT_BUILT",json.dumps({"basins":361,"columns":len(COLS),"climate_values_excluded":CLIMATE,"tables":9,"figure_source_files":10}),flush=True)

def run_script(script,root,log):
    with log.open("w") as f:
        result=subprocess.run([sys.executable,"-u",str(script)],cwd=root,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(log.read_text()[-5000:])

def replay(a):
    root=a.kit.resolve()
    files=verify(root)
    data=pd.read_csv(root/"data/basin_model_inputs.csv")
    assert list(data.columns)==COLS
    climate=pd.read_csv(a.climate)
    assert climate.basin.is_unique and len(climate)==len(data)
    h=data.merge(climate[["basin"]+CLIMATE],on="basin",validate="one_to_one",sort=False)
    assert h.basin.tolist()==data.basin.tolist()
    assert np.isfinite(h[BASE+TIME+SPACE+Y]).all().all()
    assert np.allclose(h.low_precip,-np.log1p(h.bio12),atol=2e-12)
    e=pd.read_csv(root/"data/early_reference_membership.csv")
    c=pd.read_csv(root/"data/context_pool_packing.csv")
    climate_check=None
    if a.frozen_panel is not None:
        expected=pd.read_csv(a.frozen_panel).query("frame == 'static'")
        climate_check=compare(h,expected,["basin"],CLIMATE,"source climate reconstruction")
    # All climate-joined intermediates and old figure renders remain in a private
    # temporary directory. Only comparison receipts leave this function.
    with tempfile.TemporaryDirectory(prefix="suiiki-model-replay-") as work:
        work=Path(work)
        for folder in ["common_input","spell_input","redundancy_input","synthesis_input","logs","context_results"]:
            (work/folder).mkdir()
        h.drop(columns=["local_nnd_ses","red_ses","unique_ses"]).to_csv(work/"common_input/common_panel.csv",index=False)
        e.to_csv(work/"spell_input/early_spell_panel.csv",index=False)
        pd.concat([h[["basin","local_nnd_ses"]].assign(group="all"),h[["basin","red_ses","unique_ses"]].assign(group="feeding")],ignore_index=True).to_csv(work/"redundancy_input/redundancy_metrics.csv",index=False)
        run_script(root/"code/fish_macro_synthesis.py",work,work/"logs/synthesis.log")
        for file in ["panel","fits","effects","transfer"]:
            shutil.copyfile(work/"synthesis_results"/(file+".csv"),work/"synthesis_input"/(file+".csv"))
        run_script(root/"code/fish_macro_paper.py",work,work/"logs/coverage.log")
        # Original context code after upstream trait-pool calculation. The pool
        # values are already centred exactly as in the archived analysis panel.
        context=h.set_index("basin").loc[c.basin].reset_index()
        context["pool_packing"]=c.pool_packing.to_numpy()
        context["early"]=context.basin.isin(e.basin)
        context["disjoint"]=~context.early&~context.block.isin(e.block)
        context.to_csv(work/"context_input.csv",index=False)
        original=(root/"code/fish_morph_context.py").read_text()
        prefix="""from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm,json
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path('context_results')
h=pd.read_csv('context_input.csv')
pool=pd.DataFrame({'pool_n': [], 'pool_packing': []})
"""
        start=original.index("B=[v for v in C")
        stop=original.index("# Center pool within region",start)
        suffix=original.index("cols=list(dict.fromkeys(B+T+mods))",stop)
        end=original.index("frame=dict(n=len(h)",suffix)
        script=work/"context_model_replay.py"
        script.write_text(prefix+original[start:stop]+original[suffix:end])
        shutil.copyfile(root/"code/fish_habitat_amount.py",work/"fish_habitat_amount.py")
        run_script(script,work,work/"logs/context.log")
        checks={name:compare(pd.read_csv(work/file),pd.read_csv(root/"tables"/name),keys,values,name) for name,file,keys,values in TABLES}
    a.output.mkdir(parents=True,exist_ok=True)
    answer={"status":"passed","scope":"Model-level replay on the frozen 361-basin data; contextual pool score precomputed; not independent biological replication",
            "tables":checks,"total_table_rows":sum(v["rows"] for v in checks.values()),"climate_reconstitution_comparison":climate_check,"kit_inventory_verified":len(files)}
    dump(a.output/"model_replay_receipt.json",answer)
    print("REPLAY_PASSED",json.dumps(answer),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(); sub=p.add_subparsers(dest="mode",required=True)
    q=sub.add_parser("build")
    for v in ["panel","context","early","submission","climate-receipt","rights","dictionary","readme","output"]:
        q.add_argument("--"+v,type=Path,required=True)
    q=sub.add_parser("replay")
    for v in ["kit","climate","output"]:q.add_argument("--"+v,type=Path,required=True)
    q.add_argument("--frozen-panel",type=Path)
    a=p.parse_args()
    if a.mode=="build":build(a)
    else:replay(a)
