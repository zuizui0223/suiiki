# Expanded continuous donor corridor results (completed)
Acquisition [52676871087](https://github.com/zuizui0223/suiiki/actions/runs/52676871087), macro [52680446735](https://github.com/zuizui0223/suiiki/actions/runs/52680446735), fixed effects [52680767590](https://github.com/zuizui0223/suiiki/actions/runs/52680767590), all success. 2802 / 2802 satellite files acquired, 257268 reach-months; wet 44515, non-detection 72589, unknown 140164. Unknown is not dry. Eligibility gate strongly reduced geography, particularly annual Palearctic.

| mode | region | pairs | qualified | risk | observed positive donor | fresh |
|---|---|---:|---:|---:|---:|---:|
| annual | Australasia | 883 | 305 | 1313 | 731 | 4 |
| annual | Nearctic | 698 | 317 | 3385 | 1255 | 84 |
| annual | Neotropics | 86 | 66 | 1908 | 474 | 0 |
| annual | Palearctic | 4456 | 38 | 297 | 130 | 7 |
| recent | Australasia | 799 | 479 | 1925 | 1157 | 25 |
| recent | Nearctic | 130 | 99 | 2140 | 693 | 0 |
| recent | Neotropics | 86 | 76 | 2199 | 545 | 0 |
| recent | Palearctic | 937 | 139 | 655 | 183 | 18 |

## Block-equal Brier gains, held-out corridors purged
Positive favors candidate, distinct from row-weighted Brier; 95% interval omitted when <10 blocks. The fresh-block scope is relative to old panel.
| mode | split | region | candidate | reference | n | blocks | gain | 95% CI |
|---|---|---|---|---|---:|---:|---:|---|
| annual | river_block | ALL | generic | water | 6903 | 24 | -0.000235 | -0.000927 to 0.000495 |
| annual | river_block | ALL | presence | generic | 6903 | 24 | -0.002369 | -0.006422 to 0.000916 |
| annual | river_block | ALL | presence | water | 6903 | 24 | -0.002604 | -0.006712 to 0.000864 |
| annual | river_block | ALL | static | presence | 6903 | 24 | -0.000216 | -0.001203 to 0.000767 |
| annual | river_block | ALL | dynamic | static | 6903 | 24 | -0.000459 | -0.001445 to 0.000337 |
| annual | river_block | ALL | neutral | dynamic | 6903 | 24 | -0.000475 | -0.002080 to 0.000934 |
| annual | river_block | ALL | boids | neutral | 6903 | 24 | -0.000425 | -0.001652 to 0.000643 |
| annual | river_block | ALL | boids | dynamic | 6903 | 24 | -0.000900 | -0.002846 to 0.001049 |
| annual | river_block | ALL | boids | water | 6903 | 24 | -0.004180 | -0.009600 to 0.000144 |
| annual | realm | Nearctic | boids | dynamic | 3385 | 5 | -0.001806 | insufficient |
| annual | realm | Palearctic | boids | dynamic | 297 | 10 | 0.000676 | -0.001995 to 0.003506 |
| annual | realm | Australasia | boids | dynamic | 1313 | 8 | -0.003111 | insufficient |
| annual | realm | Neotropics | boids | dynamic | 1908 | 1 | 0.000328 | insufficient |
| annual | fresh_block | ALL | generic | water | 816 | 9 | 0.000926 | insufficient |
| annual | fresh_block | ALL | presence | generic | 816 | 9 | -0.006869 | insufficient |
| annual | fresh_block | ALL | presence | water | 816 | 9 | -0.005943 | insufficient |
| annual | fresh_block | ALL | static | presence | 816 | 9 | 0.001260 | insufficient |
| annual | fresh_block | ALL | dynamic | static | 816 | 9 | -0.001415 | insufficient |
| annual | fresh_block | ALL | neutral | dynamic | 816 | 9 | -0.000044 | insufficient |
| annual | fresh_block | ALL | boids | neutral | 816 | 9 | -0.000601 | insufficient |
| annual | fresh_block | ALL | boids | dynamic | 816 | 9 | -0.000645 | insufficient |
| annual | fresh_block | ALL | boids | water | 816 | 9 | -0.006743 | insufficient |
| annual | fresh_block_project | ALL | generic | water | 816 | 9 | -0.002220 | insufficient |
| annual | fresh_block_project | ALL | presence | generic | 816 | 9 | -0.009040 | insufficient |
| annual | fresh_block_project | ALL | presence | water | 816 | 9 | -0.011261 | insufficient |
| annual | fresh_block_project | ALL | static | presence | 816 | 9 | -0.001896 | insufficient |
| annual | fresh_block_project | ALL | dynamic | static | 816 | 9 | -0.002663 | insufficient |
| annual | fresh_block_project | ALL | neutral | dynamic | 816 | 9 | -0.000584 | insufficient |
| annual | fresh_block_project | ALL | boids | neutral | 816 | 9 | -0.002215 | insufficient |
| annual | fresh_block_project | ALL | boids | dynamic | 816 | 9 | -0.002798 | insufficient |
| annual | fresh_block_project | ALL | boids | water | 816 | 9 | -0.018618 | insufficient |
| recent | river_block | ALL | generic | water | 6919 | 31 | -0.000323 | -0.001000 to 0.000338 |
| recent | river_block | ALL | presence | generic | 6919 | 31 | -0.000590 | -0.004805 to 0.003086 |
| recent | river_block | ALL | presence | water | 6919 | 31 | -0.000913 | -0.005306 to 0.003055 |
| recent | river_block | ALL | static | presence | 6919 | 31 | -0.001214 | -0.003630 to 0.000318 |
| recent | river_block | ALL | dynamic | static | 6919 | 31 | 0.001814 | -0.000319 to 0.004553 |
| recent | river_block | ALL | neutral | dynamic | 6919 | 31 | 0.000055 | -0.000326 to 0.000485 |
| recent | river_block | ALL | boids | neutral | 6919 | 31 | -0.000116 | -0.000316 to 0.000045 |
| recent | river_block | ALL | boids | dynamic | 6919 | 31 | -0.000061 | -0.000543 to 0.000421 |
| recent | river_block | ALL | boids | water | 6919 | 31 | -0.000373 | -0.005010 to 0.003973 |
| recent | realm | Nearctic | boids | dynamic | 2140 | 2 | -0.001131 | insufficient |
| recent | realm | Palearctic | boids | dynamic | 655 | 20 | 0.000425 | 0.000009 to 0.000968 |
| recent | realm | Australasia | boids | dynamic | 1925 | 8 | 0.000599 | insufficient |
| recent | realm | Neotropics | boids | dynamic | 2199 | 1 | -0.000315 | insufficient |
| recent | fresh_block | ALL | generic | water | 147 | 10 | 0.000589 | -0.000223 to 0.001783 |
| recent | fresh_block | ALL | presence | generic | 147 | 10 | -0.004702 | -0.014667 to 0.003810 |
| recent | fresh_block | ALL | presence | water | 147 | 10 | -0.004113 | -0.014285 to 0.004509 |
| recent | fresh_block | ALL | static | presence | 147 | 10 | -0.001853 | -0.006133 to 0.001144 |
| recent | fresh_block | ALL | dynamic | static | 147 | 10 | 0.001449 | -0.003706 to 0.006790 |
| recent | fresh_block | ALL | neutral | dynamic | 147 | 10 | 0.000376 | -0.000214 to 0.001063 |
| recent | fresh_block | ALL | boids | neutral | 147 | 10 | 0.000089 | -0.000125 to 0.000362 |
| recent | fresh_block | ALL | boids | dynamic | 147 | 10 | 0.000464 | -0.000272 to 0.001396 |
| recent | fresh_block | ALL | boids | water | 147 | 10 | -0.004053 | -0.015077 to 0.006032 |
| recent | fresh_block_project | ALL | generic | water | 147 | 10 | -0.003218 | -0.009093 to 0.002380 |
| recent | fresh_block_project | ALL | presence | generic | 147 | 10 | -0.008985 | -0.031436 to 0.006326 |
| recent | fresh_block_project | ALL | presence | water | 147 | 10 | -0.012203 | -0.040467 to 0.007885 |
| recent | fresh_block_project | ALL | static | presence | 147 | 10 | -0.008687 | -0.023516 to 0.000869 |
| recent | fresh_block_project | ALL | dynamic | static | 147 | 10 | 0.001035 | -0.002553 to 0.006168 |
| recent | fresh_block_project | ALL | neutral | dynamic | 147 | 10 | 0.000220 | -0.000424 to 0.000976 |
| recent | fresh_block_project | ALL | boids | neutral | 147 | 10 | -0.001422 | -0.003748 to -0.000121 |
| recent | fresh_block_project | ALL | boids | dynamic | 147 | 10 | -0.001201 | -0.003864 to 0.000433 |
| recent | fresh_block_project | ALL | boids | water | 147 | 10 | -0.021056 | -0.062288 to 0.006913 |
Global boids increment not supported. Recent Palearctic leave-realm-out gain against dynamic is small positive with interval barely excluding zero, but this does not isolate boids from neutral and is not improvement against water baseline; multiple exploratory regional contrasts.

## Conditional associations
- annual, ALL, source_presence: 6401 records, 20 clusters, beta 0.027753 CI -0.032495 to 0.088002
- annual, ALL, continuous_path: 145 records, 3 clusters, INSUFFICIENT
- annual, ALL, reactivating_path: 84 records, 2 clusters, INSUFFICIENT
- annual, ALL, upper_path: 44 records, 2 clusters, INSUFFICIENT
- annual, ALL, agent_arrival: 18 records, 2 clusters, INSUFFICIENT
- annual, ALL, agent_niche: 402 records, 7 clusters, INSUFFICIENT
- recent, ALL, source_presence: 6252 records, 27 clusters, beta 0.065392 CI -0.003456 to 0.134240
- recent, ALL, continuous_path: 145 records, 4 clusters, INSUFFICIENT
- recent, ALL, reactivating_path: 119 records, 4 clusters, INSUFFICIENT
- recent, ALL, upper_path: 48 records, 6 clusters, INSUFFICIENT
- recent, ALL, agent_arrival: 0 records, 0 clusters, INSUFFICIENT
- recent, ALL, agent_niche: 464 records, 9 clusters, INSUFFICIENT
- recent, Palearctic, source_presence: 487 records, 16 clusters, beta 0.042210 CI -0.020821 to 0.105241
Independent source effect uncertain; movement contrasts not estimable under frozen support gates. Not evidence of zero ecological response. Next exploratory audit examines continuous path water support, reach-cluster purge, matched exposure windows, and relaxed quality gate coverage only. No post-result confirmatory claim.


## Exploratory donor-corridor support audit (2026-12-30)
Run: https://github.com/zuizui0223/suiiki/actions/runs/52682027659 (success).
Post-outcome exploration, not prospective confirmation. Partial water fraction and source-side contiguous prefix are not verified passability; wet-only lower and unknown-permitted upper are extrema. Shared-reach connected clusters are kept apart. No fits at relaxed coverage gates.
- Exact annual/recent common keys: 3483.
- Source indicator, recent newly recovered pairs: beta 0.055714, CI [0.005359, 0.106068], 2952 risk rows, 360 pairs, 25 clusters; same-key matched-window recent estimate 0.025238 [-0.030372, 0.080848], 3271 informative rows, 10 clusters. New pairs are not necessarily independent untouched basins.
- Positive-donor recent neutral-arrival association: beta 1.308122 [1.114265, 1.501978], 460 informative rows, 62 pairs, 10 clusters; conditional linear probability association, not causal or independent predictive gain. Recent observed-wet route fraction beta -0.442218 [-0.748970,-0.135466], upper -0.527217 [-0.732310,-0.322124]; interpretation uncertain and metric-specific.
- Positive-donor boids arrival zero in 99.65% annual and 99.61% recent rows; informative within-pair rows 18/0. Niche informative rows 402/464, only 7/9 clusters. Partial water fraction informative 1328/1043, source-side prefix 775/521.
- Palearctic coverage gate (mean/min month 0.65/0.40) annual 38/4456, recent 139/937 pairs. Relaxed 0.40/0.10 potential 141/4456 and 212/937, not fitted.
- Shared-reach purge, positive-donor recent n=2578, 29 clusters: path vs dynamic +0.000362 [-0.002062,0.002794]; neutral vs path +0.001268 [-0.000230,0.003523]; boids arrival vs neutral -0.000658 [-0.002064,0.000068]; niche vs arrival -0.000345 [-0.000989,0.000101]. Annual n=2590, 20 clusters: all these intervals include 0.
- Fresh block plus project positive-donor recent n=54, 8 clusters: path vs dynamic +0.010471, arrival vs neutral -0.000039, niche vs arrival -0.001248; no intervals under support gate. Annual n=259, 5 clusters likewise no intervals. No confirmed generalization.
Next priority: independently verified wet/dry and movement calibration on predeclared separate basins; do not tune to the exploratory positive result or reinterpret unknown as dry.
