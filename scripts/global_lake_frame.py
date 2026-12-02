"""Build a reproducible probability sample of global HydroLAKES pour points.
Not a census of all dynamic water; covers lakes/reservoirs >=1 km2 within JRC latitude domain.
"""
import argparse
import csv
import hashlib
import heapq
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import tempfile
import zipfile
import shapefile

SOURCE = "https://data.hydrosheds.org/file/hydrolakes/HydroLAKES_points_v10_shp.zip"
PARQUET = "https://data.source.coop/nthh/hydrolakes/hydrolakes-polygons-v1.0.parquet"
SALT = "suiiki-global-lake-frame-v0.1-20261202"
N_MAX = 10
N_FIRST = 3

def tile(lon, lat):
    x = int(math.floor(lon / 10) * 10)
    y = int(math.ceil(lat / 10) * 10)
    return f"{abs(x)}{'W' if x < 0 else 'E'}_{abs(y)}{'S' if y < 0 else 'N'}"

def window(lon, lat):
    dy = 12.5 / 111.195
    dx = 12.5 / (111.195 * math.cos(math.radians(lat)))
    return [lon-dx, lat-dy, lon+dx, lat+dy]

def size_class(a):
    return "1_10" if a < 10 else "10_100" if a < 100 else "100_plus"

def records(src):
    if src is not None:
        with tempfile.TemporaryDirectory() as tmp:
            with zipfile.ZipFile(src) as z:
                for ext in ("shp", "shx", "dbf"):
                    hits = [n for n in z.namelist() if Path(n).name.lower() == f"hydrolakes_points_v10.{ext}"]
                    if len(hits) != 1:
                        raise ValueError(f"Expected one HydroLAKES_points_v10.{ext}: {hits}")
                    with z.open(hits[0]) as inp, open(Path(tmp)/f"points.{ext}", "wb") as dest:
                        shutil.copyfileobj(inp, dest)
            with shapefile.Reader(str(Path(tmp)/"points"), encodingErrors="replace") as reader:
                fields = {f[0].lower(): f[0] for f in reader.fields[1:]}
                needed = [fields[k] for k in ("hylak_id", "lake_area", "continent", "lake_type", "pour_long", "pour_lat")]
                for sr in reader.iterShapeRecords(fields=needed):
                    r = {k.lower(): v for k,v in sr.record.as_dict().items()}
                    yield r, r["pour_long"], r["pour_lat"]
    else:
        import fsspec
        import pyarrow.parquet as pq
        with fsspec.open(PARQUET, "rb", block_size=4*1024*1024) as stream:
            pf = pq.ParquetFile(stream)
            print("Parquet fields:", pf.schema_arrow.names, flush=True)
            fields = {n.lower():n for n in pf.schema_arrow.names}
            needed = [fields[k] for k in ("hylak_id", "lake_area", "continent", "lake_type", "pour_long", "pour_lat")]
            for batch in pf.iter_batches(batch_size=32768, columns=needed):
                for row in batch.to_pylist():
                    r = {k.lower():v for k,v in row.items()}
                    yield r, r["pour_long"], r["pour_lat"]


def run(src, out, source):
    counts = Counter()
    exclusion = Counter()
    heaps = defaultdict(list)
    ids = set()
    selected_digest = hashlib.sha256()
    for r, lon, lat in records(src):
        selected_digest.update((json.dumps(r, sort_keys=True, default=str)+"\n").encode())
        lake_id = int(r["hylak_id"])
        if lake_id in ids:
            raise ValueError(f"Duplicate lake ID {lake_id}")
        ids.add(lake_id)
        if lon is None or lat is None:
            exclusion["missing_geometry"] += 1
            continue
        lon, lat = float(lon), float(lat)
        area = float(r["lake_area"] or 0)
        if not (math.isfinite(lon) and math.isfinite(lat) and math.isfinite(area)):
            exclusion["nonfinite"] += 1
            continue
        if area < 1:
            exclusion["area_below_1km2"] += 1
            continue
        if not (-180 <= lon < 180 and -60 < lat < 80):
            exclusion["outside_jrc_nominal_domain"] += 1
            continue
        bbox = window(lon, lat)
        if not (-60 <= bbox[1] and bbox[3] <= 80):
            exclusion["window_outside_latitude_domain"] += 1
            continue
        cont = str(r["continent"]).strip()
        lake_type = str(r["lake_type"]).strip()
        if not cont:
            exclusion["missing_continent"] += 1
            continue
        stratum = (cont, size_class(area))
        counts[stratum] += 1
        rank = int(hashlib.sha256(f"{SALT}:{lake_id}".encode()).hexdigest(), 16)
        tile_ids = sorted({tile(x,y) for x in (bbox[0],bbox[2]) for y in (bbox[1],bbox[3])}) if bbox[0] >= -180 and bbox[2] < 180 else []
        rec = {"lake_id": lake_id, "continent": cont, "area_class": stratum[1],
               "lake_type": lake_type, "lake_area_km2": area, "lon": lon, "lat": lat,
               "west": bbox[0], "south": bbox[1], "east": bbox[2], "north": bbox[3],
               "tiles": ";".join(tile_ids), "single_tile_ready": len(tile_ids)==1,
               "rank_sha256": f"{rank:064x}"}
        q = heaps[stratum]
        item = (-rank, lake_id, rec)
        if len(q) < N_MAX:
            heapq.heappush(q, item)
        elif item > q[0]:
            heapq.heapreplace(q, item)
    rows = []
    strata = []
    for s in sorted(counts):
        count = counts[s]
        sampled = sorted(heaps[s], reverse=True)
        strata.append({"continent":s[0], "area_class":s[1], "eligible_n":count,
                       "sample_n":len(sampled), "first_wave_n":min(N_FIRST,len(sampled))})
        for i, (_, _, rec) in enumerate(sampled, 1):
            rec["stratum_n"] = count
            rec["sample_order"] = i
            rec["first_wave"] = i <= N_FIRST
            rec["inclusion_probability_full"] = len(sampled) / count
            rec["inclusion_probability_first"] = min(N_FIRST,len(sampled)) / count
            rows.append(rec)
    if not rows:
        raise ValueError("Empty global sample")
    out.mkdir(parents=True, exist_ok=True)
    with (out/"lake_sample.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    digest = None
    if src is not None:
        with src.open("rb") as f:
            digest = hashlib.file_digest(f,"sha256").hexdigest()
    summary = {"source":source, "source_sha256":digest, "selected_fields_stream_sha256":selected_digest.hexdigest(), "salt":SALT,
               "source_lakes":len(ids), "eligible_n":sum(counts.values()),
               "exclusions":dict(exclusion), "strata":strata, "sample_n":len(rows),
               "first_wave_n":sum(r["first_wave"] for r in rows),
               "first_wave_single_tile_n":sum(r["first_wave"] and r["single_tile_ready"] for r in rows),
               "scope":"lake outlet windows, not all inland wetlands or rivers; no outcome-based exclusions",
               "license":"HydroLAKES CC-BY 4.0; Messager et al. 2016 doi:10.1038/ncomms13603"}
    (out/"frame_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2), flush=True)

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--zip", type=Path)
    p.add_argument("--source", default=None)
    p.add_argument("--out", type=Path, required=True)
    a=p.parse_args()
    run(a.zip,a.out,a.source or (SOURCE if a.zip else PARQUET))
