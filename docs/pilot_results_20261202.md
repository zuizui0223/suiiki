# Pilot results — 2026-12-02

Source run: https://github.com/zuizui0223/suiiki/actions/runs/46815333884 (all four jobs completed successfully, commit e41729d). Four purposive windows, 36 monthly images per window = 144 raster windows, 145 fixed training anchors in total. These are exploratory, not global inference.

| Site | Anchors | Year | Known-water gap (pp) | Conservative lower (pp) | Conservative upper (pp) | Chronology minus shuffled mean (pp) |
|---|---:|---:|---:|---:|---:|---:|
| Tonle Sap | 53 | 2023 | 7.6197 | 0 | 33.7083 | 0.5109 |
| Tonle Sap | 53 | 2024 | 7.6197 | 0 | 24.3106 | 2.8280 |
| Pantanal | 49 | 2023 | 0.1276 | 0.0425 | 0.1701 | 0 |
| Pantanal | 49 | 2024 | 0 | 0 | 0 | 0 |
| Okavango | 11 | 2023 | 0 | 0 | 0 | 0 |
| Okavango | 11 | 2024 | 0 | 0 | 0 | 0 |
| Kafue | 32 | 2023 | 0 | 0 | 1.8145 | 0 |
| Kafue | 32 | 2024 | 0 | 0 | 0 | 0 |

4-neighbor results from stdout; full per-window annual and monthly results, hashes and anchor coordinates are in artifacts. At Tonle Sap, Sep/Oct 2023 known fraction 0.620/0.672; July 2024 0.610. The known-water gap is nonzero but missingness prevents a positive conservative lower bound from this first (difference-of-fractions) calculation. Only Pantanal 2023 gives a strictly positive conservative lower bound, one directed pair out of 2352. The temporal gap is conditional on Jan-to-Dec endpoint and intermediate-anchor waiting rules, not necessarily an order-only effect; interior-month shuffle separately probes order. Absence of a gap is not absence of dynamic habitat or movement effects. No species data used.

Next: pairwise sharper missingness bounds, fixed-duration rolling windows, explicit area controls; global stratified frame before generalization. No outcome-based replacement or claim of realized dispersal.

Global frame first attempt: run 46815591153 returned HTTP 403 for the HydroLAKES official ZIP; subsequent acquisition uses legacy ZIP or column-projected GeoParquet mirror, with source provenance preserved. Do not treat missing sample as a null result.
