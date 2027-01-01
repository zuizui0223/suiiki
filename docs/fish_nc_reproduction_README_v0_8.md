# Temporal habitat configuration reveals contrasting facets of freshwater fish diversity — minimum model-input reproduction kit

Manuscript v0.8, frozen 361-basin frame. **Author-review candidate, not a public deposition**. This is a model-level kit rather than a copy of all source data. The raw fish, shape, river and raster archives are not included. WorldClim-derived values are deliberately not redistributed; the original input archives are retrieved by the reader from their providers, subject to their terms. Read DATA_RIGHTS.md before sharing. No author or publisher permissions are inferred and no permanent DOI has yet been minted.

## Contents
- data/basin_model_inputs.csv: one row per basin, only the columns used by the frozen models and figure map, with all climate fields omitted.
- data/early_reference_membership.csv: 256 analysis-basin memberships; the exact same early and disjoint subsets can be recovered.
- data/context_pool_packing.csv: the frozen region-centred pool predictor for 359 context basins, in original model row order.
- tables: nine frozen supplementary CSV tables.
- figure_source_data: ten frozen CSVs for all five figures.
- code: original synthesis, supplementary coverage, context and figure code plus the reproducibility wrappers. The original context script also documents upstream pool computation; this kit does not include the raw species-pool inputs.
- provenance: checksums, source-run IDs, WorldClim source receipt and source-attribution notes.

## Reproduce the model-level results

Use Python 3.11 in a clean environment. Install the pinned packages; the model scripts operate in a temporary workspace and only comparison summaries are written out. Run from the kit directory:

```bash
python -m venv ../suiiki-repro-venv
. ../suiiki-repro-venv/bin/activate
pip install -r requirements.txt
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
# Keep all climate material in a private directory outside this kit.
mkdir -p ../private_climate ../replay_audit
python code/fish_nc_climate_restore.py \
  --basins data/basin_model_inputs.csv \
  --source-receipt provenance/worldclim_original.json \
  --output ../private_climate/basin_climate.csv \
  --receipt ../replay_audit/climate_source_receipt.json
python code/fish_nc_reproduction_kit.py replay \
  --kit . --climate ../private_climate/basin_climate.csv \
  --output ../replay_audit
```

The restoration computes the original four climate zonal means from the exact pinned public source archives (WorldClim and Tedesco basin geometry). Do not circulate the resulting climate CSV without checking WorldClim's terms. If the provider archive changes, the checksum fails rather than silently replacing environmental data. No substitute climate dataset is used. The model replay compares every row and all numerical statistics in Supplementary Tables S1–S9 with the frozen references. It reuses the original scripts and the already calculated morphological, water-sequence and contextual pool summaries; it is not an upstream rederivation of these summaries or independent ecological validation.

## Upstream provenance

The source analysis code remains at https://github.com/zuizui0223/suiiki; original synthesis commit a0f463232ccbde4adfd8287c1084eb4d0c6c24db and coverage script commit 3ab743faea6ae36fb43218d11c7063457d166e6d. Original runs are enumerated in provenance/input_manifest.json; v0.8 manuscript package run 53112704796. Read the manuscript Methods and Supplementary Information for upstream procedures. GitHub Actions archives are temporary; the candidate must be reviewed for publication rights and deposited in a durable repository before representing it as publicly archived.

The input frame and quantitative results have not changed. No new eDNA analysis is included.
