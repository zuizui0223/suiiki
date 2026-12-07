"""Bounded source inventory for Dibble et al. 2015.
Reuse the earlier ScienceBase public source audit, not old outcome analyses.
"""
import argparse
from pathlib import Path
import stream_lifestage_acquire as gate
DOI="10.5066/F79P2ZQ2"
ID="556cb83ae4b0d9246a9f979e"
def run(out,raw):
    # Resolve the authoritative catalog item independently against the DOI.
    r=gate.get_json(gate.API+"/item/"+ID,{"format":"json"})
    gate.require(r.get("id")==ID and DOI.lower() in __import__("json").dumps(r).lower() and "tailwater" in str(r.get("title","")).lower(),"Official tailwater source identity")
    gate.SOURCES["tailwater"]={"doi":DOI,"title_parts":["tailwater"],"sciencebase_id":ID}
    gate.run("tailwater",out,raw)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();run(a.out,a.raw)
