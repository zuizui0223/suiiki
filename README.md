# suiiki — Dynamic aquatic landscapes

Independent macroecology project: **does the temporal ordering of inundation change potential aquatic connectivity beyond water area and static habitat maps?**

Phase 0: exploratory satellite pilot, not a biological movement study. JRC Global Surface Water Monthly History v1.5 (2022–2024), 30 m, four inland floodplain windows, 2022 fixed anchors, 2023–2024 evaluation. No data are treated as unknown, not dry. Compare known-water and permissive unknown-water bounds, 4/8 adjacency, time-ordered versus static union and shuffled interior-month order. The native pixel grid is preserved.

See [protocol](docs/protocol.md), [runner](scripts/pilot.py) and [Actions](../../actions). Run locally with Python 3.11:
```sh
pip install -r requirements.txt
python scripts/pilot.py --self-test
python scripts/pilot.py --site tonle_sap --out results/tonle_sap.json
```

Source: EC JRC/Google. Pekel et al. (2016), Nature, doi:10.1038/nature20584. Public COG mirror: https://source.coop/epoch/jrc-global-surface-water-monthly . No raw remote sensing rasters are redistributed.
