# Archived input replay — 2027-01-02

Status: original exposure and model code reproduced exactly; new water acquisition is still running. This receipt is an independent local read-only audit of existing Actions artifacts, not the new spatial or historical test. The in-progress run is [53226471345](https://github.com/zuizui0223/suiiki/actions/runs/53226471345), at e46a25951a9d067717794ed1ca56027e7753c904. No change to frozen v0.8 or that run.

## Input integrity

- Original synthesis artifact 18321674190, panel.csv SHA256 `345475ed6394817c6922cb9cbd99ce8ba16b732f2174d78dcf5b72ef0df7603a`.
- Original early spell artifact 18293827791, early_spell_panel.csv SHA256 `20306f836021860cd3209caf167737456114dfe6471952a79022437b1c2cb91a`.
- All 24 original chronology-shard artifacts in run 52745763062: ZIP SHA256 digests verified before extracting monthly.csv; no duplicate basin/draw/month records.
- Original frame artifact 18237219507 vs current frame artifact 18437055235: exact equality of basin, draw, source occurrence key, cell ID and coordinates of coarse 0.01° cells for 8,664 original draws. All 361 basins have 240 additional planned draws (86,640 fresh, 95,304 total), 91 tiles.

## Descriptor replay

Run `descriptor` in scripts/fish_water_remeasurement_reduce.py on the real archived 2022–24 states, pivoted to all 361 basins × 24 original draws × 36 months; missing rows filled as code 255 (unknown). Source records: 311,893 of 311,904 planned. All 361 pass the frozen descriptor support rules. Maximum absolute discrepancy across every basin and every one of the 12 water variables: 3.56e-15.

| descriptor | maximum absolute difference |
|---|---:|
| observed_fraction | 1.11e-16 |
| within_pixel_variance | 9.71e-17 |
| variable_draw_share | 0 |
| dry6_null | 3.33e-15 |
| wet3_null | 3.55e-15 |
| interannual_variance | 9.89e-17 |
| mean_fraction | 8.33e-17 |
| recurrence | 9.37e-17 |
| continuity | 9.71e-17 |
| dry6_excess | 3.33e-15 |
| wet3_excess | 3.52e-15 |
| calendar_excess | 9.89e-17 |

## Independent numerical model replay

Read the verified static synthesis panel and 256 early membership rows, reconstruct the M3 and M3i matrices using original early population standard deviations and realm indicators. Compute OLS coefficients by least squares and 66-block cluster sandwich covariance with small-sample correction G/(G-1) × (N-1)/(N-K) and t(65) confidence bounds. The six focal coefficient and both CI endpoints match archived effects.csv to <1e-8.

| term/outcome | beta | 95% CI |
|---|---:|---:|
| wet3 excess / NND SES | -0.265037 | [-0.398787, -0.131288] |
| wet3 excess / all FDis | -0.223138 | [-0.368662, -0.077615] |
| continuity / locomotion FDis | +0.317836 | [+0.144710, +0.490963] |
| continuity / locomotion minus feeding | +0.376916 | [+0.144386, +0.609446] |
| dry6 excess / richness minus locomotion | +0.287314 | [+0.081901, +0.492727] |
| calendar excess × graph isolation / red minus unique | -0.251476 | [-0.362117, -0.140834] |

These checks validate that any new comparison measures changed environmental sampling, not accidental changes to the established descriptor or model implementation. They do not establish persistence of associations after remeasurement. New 24/96/240-draw results and historical cross-edition results remain pending acquisition and the queued reducer. No new analysis interpretation, manuscript change, or independent fauna claim.
