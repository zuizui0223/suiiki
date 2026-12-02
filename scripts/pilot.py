"""Read native JRC monthly COG windows and compute conditional temporal opportunity."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import from_bounds
from scipy import ndimage

SITES = {
    "tonle_sap": ("100E_20N", (104.00, 12.55, 104.25, 12.80)),
    "okavango": ("20E_10S", (22.65, -19.45, 22.90, -19.20)),
    "pantanal": ("60W_10S", (-57.55, -18.55, -57.30, -18.30)),
    "kafue": ("20E_10S", (27.45, -15.85, 27.70, -15.60)),
}
MIRROR = "https://data.source.coop/epoch/jrc-global-surface-water-monthly/v1_5"
OFFICIAL = "https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/download2024/monthlyhistory/VER1-5"


def read_month(tile, bbox, year, month):
    ym = f"{year}_{month:02d}"
    name = f"monthlyhistory_{tile}_v1_5_{ym}.tif"
    errors = []
    for root in (MIRROR, OFFICIAL):
        url = f"{root}/{year}/{ym}/{name}"
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                              GDAL_HTTP_MAX_RETRY="2", GDAL_HTTP_RETRY_DELAY="2",
                              GDAL_HTTP_TIMEOUT="45",
                              CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
                with rasterio.open(url) as ds:
                    if ds.crs is None or ds.crs.to_epsg() != 4326:
                        raise ValueError(f"Unexpected CRS {ds.crs}")
                    if ds.bounds.left > bbox[0] or ds.bounds.bottom > bbox[1] or ds.bounds.right < bbox[2] or ds.bounds.top < bbox[3]:
                        raise ValueError("Window is outside source tile")
                    win = from_bounds(*bbox, ds.transform).round_offsets().round_lengths()
                    raw = ds.read(1, window=win, masked=False)
                    arr = raw.copy()
                    if ds.nodata == 255:
                        arr[arr == 255] = 0
                    if not np.isin(arr, [0, 1, 2]).all():
                        raise ValueError(f"Unknown classes {np.unique(arr)}")
                    if arr.size == 0:
                        raise ValueError("Empty window")
                    transform = tuple(ds.window_transform(win))[:6]
                    return arr.astype(np.uint8), transform, {
                        "year": year, "month": month, "url": url,
                        "raw_sha256": hashlib.sha256(raw.tobytes()).hexdigest(),
                        "shape": list(raw.shape), "transform": list(transform),
                        "nodata": ds.nodata,
                    }
        except Exception as exc:
            errors.append(f"{root}: {exc}")
    raise RuntimeError("; ".join(errors))


def get_anchors(train):
    wet = (train == 2).sum(axis=0)
    valid = (train != 0).sum(axis=0)
    eligible = (wet >= 9) & (valid >= 10)
    h, w = wet.shape
    out = []
    for rows in np.array_split(np.arange(h), 8):
        for cols in np.array_split(np.arange(w), 8):
            if not len(rows) or not len(cols):
                continue
            rr, cc = np.where(eligible[np.ix_(rows, cols)])
            if len(rr):
                r, c = rows[rr], cols[cc]
                dist = (r - rows.mean())**2 + (c - cols.mean())**2
                i = np.lexsort((c, r, dist, -valid[r, c], -wet[r, c]))[0]
                out.append((int(r[i]), int(c[i])))
    if len(out) < 8:
        raise ValueError(f"Only {len(out)} training anchors; minimum 8")
    return np.asarray(out, dtype=int)


def matrix(mask, anchors, adjacency):
    labels, count = ndimage.label(mask, structure=ndimage.generate_binary_structure(2, adjacency))
    a = labels[anchors[:, 0], anchors[:, 1]]
    connected = (a[:, None] == a[None, :]) & (a[:, None] != 0)
    sizes = np.bincount(labels.ravel())[1:]
    share = float(sizes.max() / sizes.sum()) if len(sizes) else None
    return connected, int(count), share


def reach(matrices):
    result = matrices[0].copy()
    for m in matrices[1:]:
        result = (result.astype(np.int32) @ m.astype(np.int32)) > 0
    return result


def static_union(matrices):
    union = np.logical_or.reduce(matrices)
    for k in range(len(union)):
        union |= union[:, k, None] & union[None, k, :]
    return union & np.diag(matrices[0])[:, None] & np.diag(matrices[-1])[None, :]


def fraction(m):
    n = len(m)
    return float((m.sum() - np.trace(m)) / (n * (n - 1)))


def area_rows(shape, t):
    a, b, c, d, e, f = t
    if b != 0 or d != 0 or e >= 0 or a <= 0:
        raise ValueError("Expected north-up geographic grid")
    lats = np.radians(f + e * np.arange(shape[0] + 1))
    return (6371.0088**2 * abs(math.radians(a)) * abs(np.diff(np.sin(lats))))[:, None]


def annual(stack, anchors, transform, adjacency, upper):
    monthly, mats = [], []
    area = area_rows(stack.shape[1:], transform)
    for i, arr in enumerate(stack):
        mask = (arr == 2) | ((arr == 0) if upper else False)
        m, n_components, largest = matrix(mask, anchors, adjacency)
        mats.append(m)
        prev = mats[-2] if i else None
        offdiag = ~np.eye(len(m), dtype=bool)
        monthly.append({
            "month": i+1, "known_fraction": float((arr != 0).mean()),
            "water_area_km2": float((mask * area).sum()),
            "component_count": n_components, "largest_component_pixel_share": largest,
            "available_anchors": int(np.trace(m)), "connected_pair_fraction": fraction(m),
            "edge_openings_directed": int((m & ~prev & offdiag).sum()) if i else None,
            "edge_closures_directed": int((prev & ~m & offdiag).sum()) if i else None,
        })
    dynamic, static = reach(mats), static_union(mats)
    if (dynamic & ~static).any():
        raise AssertionError("Temporal graph must be contained in static graph")
    rng = np.random.default_rng(20261202)
    shuffled = [fraction(reach([mats[0]] + [mats[j] for j in rng.permutation(np.arange(1, 11))] + [mats[-1]]))
                for _ in range(49)]
    return {"monthly": monthly, "chronological_terminal_fraction": fraction(dynamic),
            "static_union_terminal_fraction": fraction(static),
            "static_minus_chronological": fraction(static) - fraction(dynamic),
            "shuffled_mean": float(np.mean(shuffled)),
            "shuffled_q05": float(np.quantile(shuffled, .05)),
            "shuffled_q95": float(np.quantile(shuffled, .95)),
            "chronological_minus_shuffled_mean": fraction(dynamic)-float(np.mean(shuffled)),
            "shuffled_replicates": 49}, dynamic, static


def self_test():
    a = np.array([[1, 1, 0], [1, 1, 0], [0, 0, 1]], bool)
    b = np.array([[1, 0, 0], [0, 1, 1], [0, 1, 1]], bool)
    assert reach([a, b])[0, 2] and not reach([b, a])[0, 2]
    assert static_union([b, a])[0, 2]
    assert not (reach([b, a]) & ~static_union([b, a])).any()
    grid = np.array([[2, 0, 2], [1, 1, 1]], np.uint8)
    anchors = np.array([[0, 0], [0, 2]])
    low, *_ = matrix(grid == 2, anchors, 1)
    high, *_ = matrix(grid != 1, anchors, 1)
    assert not low[0, 1] and high[0, 1]
    grid = np.eye(3, dtype=bool)
    p = np.array([[0, 0], [2, 2]])
    assert not matrix(grid, p, 1)[0][0, 1] and matrix(grid, p, 2)[0][0, 1]
    assert not reach([a, np.zeros_like(a), b]).any()
    test = np.ones((12, 16, 16), dtype=np.uint8) * 2
    p = get_anchors(test)
    assert len(p) == 64
    result, *_ = annual(test, p, (0.001, 0, 0, 0, -0.001, 1), 1, False)
    assert result["chronological_terminal_fraction"] == result["static_union_terminal_fraction"] == 1
    print("self-test passed: chronology, missing-data bounds, adjacency, no dry waiting, anchors, annual pipeline")


def run(site, out):
    tile, bbox = SITES[site]
    manifest, years = [], {}
    reference = None
    for year in (2022, 2023, 2024):
        stack = []
        for month in range(1, 13):
            arr, t, meta = read_month(tile, bbox, year, month)
            if reference is None:
                reference = (arr.shape, t)
            if arr.shape != reference[0] or not np.allclose(t, reference[1], rtol=0, atol=1e-10):
                raise ValueError("Nonidentical month grid")
            stack.append(arr)
            manifest.append(meta)
            print(f"{site} {year}-{month:02d} known={(arr != 0).mean():.3f}", flush=True)
        years[year] = np.stack(stack)
    anchors = get_anchors(years.pop(2022))
    a, _, c, _, e, f = reference[1]
    output = {"status": "exploratory", "site": site, "tile": tile, "bbox": bbox,
              "source_attribution": "EC JRC/Google", "anchor_n": len(anchors),
              "anchors_lonlat": [[float(c+(col+.5)*a), float(f+(row+.5)*e)] for row,col in anchors],
              "months": manifest, "annual": {}}
    for year, stack in years.items():
        result = {}
        for adj in (1, 2):
            low, ld, ls = annual(stack, anchors, reference[1], adj, False)
            high, hd, hs = annual(stack, anchors, reference[1], adj, True)
            if (ld & ~hd).any() or (ls & ~hs).any():
                raise AssertionError("Missingness bounds violated")
            # Difference of nested quantities need not itself be monotonic.
            gap_lower = max(0., low["static_union_terminal_fraction"]-high["chronological_terminal_fraction"])
            gap_upper = high["static_union_terminal_fraction"]-low["chronological_terminal_fraction"]
            result[f"{2*adj*2}_neighbors"] = {"known_water": low, "unknown_permissive": high,
                "gap_conservative_lower": gap_lower, "gap_conservative_upper": gap_upper}
        output["annual"][str(year)] = result
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    print(json.dumps({"site": site, "anchor_n": len(anchors),
         "annual": {y: {k: {z: v[z] for z in ("gap_conservative_lower","gap_conservative_upper")} |
                {"known_gap": v["known_water"]["static_minus_chronological"],
                 "unknown_permissive_gap": v["unknown_permissive"]["static_minus_chronological"],
                 "known_chronological_minus_shuffled": v["known_water"]["chronological_minus_shuffled_mean"]}
                for k,v in a.items()} for y,a in output["annual"].items()}}, indent=2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--site", choices=SITES)
    p.add_argument("--out", type=Path)
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    if args.self_test:
        self_test()
    else:
        if args.site is None or args.out is None:
            p.error("--site and --out required")
        run(args.site, args.out)
