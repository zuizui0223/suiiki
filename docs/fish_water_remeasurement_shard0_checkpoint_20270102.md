# Remeasurement checkpoint: completed shard 0 (2027-01-02)

Source: [run 53226471345](https://github.com/zuizui0223/suiiki/actions/runs/53226471345), [monthly shard 0 job](https://github.com/zuizui0223/suiiki/actions/runs/53226471345/job/164829306204), artifact 18436967522. ZIP digest verified. Remaining 23 shards not evaluated as of this checkpoint. No change to v0.8 or the running job.

- Tile 80E_10N: all 10,172 planned basin/draw IDs returned, 44 represented basins. All 72 tile-month receipts OK (legacy VER5-0 2019–21; v1.5 2022–24).
- 2019–21: 252,930 / 366,192 observed wet/dry states (69.07%); 2022–24: 322,611 / 366,192 (88.10%). Every selected draw has at least 12 observations per era. Unknown states retained as missing, not dry.
- Original 921 draws: actual native coordinates agree with archived selected.csv (max difference 1.8e-15 degrees), and all 33,156 corresponding 2022–24 state codes agree exactly, including unknowns. This supports retrieval reproducibility, not independent ecological replication.
- 32 basins have all 264 planned draws wholly within this tile; all belong to a single Indo-Malay geographical block. The frozen support rules qualify 15/32 for fresh240 historically (17 calendar-coverage failures), 30/32 recently (2 lag-support failures). Original24 qualifies 14/32 historically and 32/32 recently. No ecological model fitted on this single block.

## Sampling precision — disjoint draw groups

Compare fresh24_01 vs fresh24_02 and fresh96_01 vs fresh96_02, respectively, among exactly the basins qualifying in all four sets within period. Report the RMSE (root mean squared difference) across basins, not the error relative to true descriptor values. Each comparison uses disjoint group indices from the same fixed sampling frame; 24- and 96-draw comparisons are not independent experimental trials.

| period | descriptor | common basins | RMSE: 24 vs 24 | RMSE: 96 vs 96 |
|---|---|---:|---:|---:|
| 2019–21 | wet3 excess | 11 | 0.0517 | 0.0211 |
| 2019–21 | dry6 excess | 11 | 0.1466 | 0.0725 |
| 2019–21 | continuity | 11 | 0.1374 | 0.0448 |
| 2019–21 | calendar excess | 11 | 0.0358 | 0.0139 |
| 2022–24 | wet3 excess | 30 | 0.0539 | 0.0200 |
| 2022–24 | dry6 excess | 30 | 0.0757 | 0.0343 |
| 2022–24 | continuity | 30 | 0.1364 | 0.0436 |
| 2022–24 | calendar excess | 30 | 0.0352 | 0.0106 |

All eight comparisons show improved repeatability with larger draw counts. Nested first-24/first-96 versus fresh240 Spearman agreement also increases for all four descriptors in both eras, but nesting makes that diagnostic less independent. Across the 15 basins supporting fresh240 in both eras, cross-period Spearman correlations are wet3 +0.364, dry6 -0.593, continuity +0.443, calendar +0.846. The eras differ in observational coverage, climate and processing edition. One geographic block is insufficient to assess broad cross-period stability. These are preliminary measurement results, not estimates of fish-diversity association.

Keep the original model and support rules unchanged. When all shards are available, evaluate global support, all 10 independent fresh24 groups and the frozen matched-basin 24/96/240 and era contrasts. If historical calendar coverage remains limiting, distinguish observational incompleteness from ecological change rather than widening the primary inclusion rules after seeing outcomes.
