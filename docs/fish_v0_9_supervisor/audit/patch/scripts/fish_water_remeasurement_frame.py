"""Freeze v0.8 cohort and original/new draws from the same occurrence support."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

PANEL_SHA = "345475ed6394817c6922cb9cbd99ce8ba16b732f2174d78dcf5b72ef0df7603a"
EARLY_SHA = "20306f836021860cd3209caf167737456114dfe6471952a79022437b1c2cb91a"
N_ORIGINAL, N_FRESH, SHARDS = 24, 240, 24

def checked_csv(path, sha):
    path = Path(path)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path
    return pd.read_csv(path)

def panel():
    d = checked_csv("synthesis/panel.csv", PANEL_SHA)
    d = d[d.frame.eq("static")].copy().reset_index(drop=True)
    e = checked_csv("early_spell/early_spell_panel.csv", EARLY_SHA)
    assert len(d) == 361 and d.basin.is_unique and d.block.nunique() == 66
    assert d.basin.isin(e.basin).sum() == 256
    return d, e

def seed(s):
    return int(hashlib.sha256(s.encode()).hexdigest()[:16], 16)

def frame():
    d, _ = panel()
    parts = pd.concat([pd.read_csv(p) for p in sorted(Path("water_shards").glob("**/parts.csv"))], ignore_index=True)
    assert len(parts) == 3980 and parts.status.eq("OK").all() and not parts.duplicated(["basin", "key"]).any()
    fs = list(Path("water_shards").glob("**/cells/*.npz"))
    lookup = {p.name: p for p in fs}
    assert len(lookup) == len(fs) == len(parts)
    rows = []
    for basin, g in parts[parts.basin.isin(d.basin)].groupby("basin"):
        ids, weights, keys = [], [], []
        for v in g.sort_values("key").itertuples():
            with np.load(lookup[v.cell_file], allow_pickle=False) as f:
                w = f["stable"] + f["dynamic"]
                ids.extend(f["ids"].tolist()); weights.extend(w.tolist()); keys.extend([v.key]*len(w))
        w = np.asarray(weights)
        assert np.isfinite(w).all() and (w > 0).all()
        orig = np.random.default_rng(seed("habitat_chronology_v1:"+basin)).choice(len(w), N_ORIGINAL, replace=True, p=w/w.sum())
        fresh = np.random.default_rng(seed("habitat_chronology_remeasure_v1:"+basin)).choice(len(w), N_FRESH, replace=True, p=w/w.sum())
        for draw,j in enumerate(np.r_[orig,fresh]):
            cell = int(ids[j])
            rows.append((basin,draw,keys[j],cell,(cell%36000)/100-180,(cell//36000)/100-90))
    p = pd.DataFrame(rows, columns=["basin","draw","key","cell","xmin","ymin"])
    assert len(p) == 361*(N_ORIGINAL+N_FRESH) and not p.duplicated(["basin","draw"]).any()
    out = Path("remeasure_frame"); out.mkdir(exist_ok=True)
    # Balanced deterministic tile allocation by actual draw count, retaining all tiles.
    counts = p.groupby("key").size().sort_index()
    load = np.zeros(SHARDS, dtype=int); tile_shard = {}
    for key, n in sorted(counts.items(), key=lambda z:(-z[1], z[0])):
        ix = int(np.argmin(load)); tile_shard[key] = ix; load[ix] += n
    p["shard"] = p.key.map(tile_shard)
    p.to_csv(out/"draws.csv",index=False)
    print("REMEASUREMENT_FRAME",len(p),p.basin.nunique(),p.key.nunique(),load.tolist(),flush=True)

if __name__ == "__main__":
    frame()
