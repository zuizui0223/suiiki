# Observed donor reappearance: completed full model
Run [52673860676](https://github.com/zuizui0223/suiiki/actions/runs/52673860676), artifact fish-observed-donor (18209162489), commit c08f73759360c82525d015f1f0bae41ac1c38b5c. All jobs succeeded.

1430 target pairs, 11076 historical-pool risk records before donor eligibility. Same project, protocol, HydroBasin, abundance unit; source site distinct, 0.15–25 km, independently snapped to a different reach within target's existing four-hop network. Source observed before exposure start; intervening gap not observed, persistence assumed. Satellite detection is not guaranteed passability.

| mode | region | records | positive source records | reappearances | blocks |
|---|---|---:|---:|---:|---:|
| annual | ALL | 4114 | 1308 | 995 | 28 |
| annual | Australasia | 196 | 64 | 65 | 3 |
| annual | Nearctic | 2585 | 754 | 616 | 2 |
| annual | Palearctic | 1333 | 490 | 314 | 23 |
| recent | ALL | 1060 | 318 | 282 | 9 |
| recent | Australasia | 184 | 70 | 63 | 3 |
| recent | Nearctic | 763 | 225 | 192 | 1 |
| recent | Palearctic | 113 | 23 | 27 | 5 |

Neotropics: zero distinct-reach mapped donor pairs despite 45 observed-neighbor target pairs. Nearctic only 2 annual blocks. Recent mode only 9 blocks overall. No global representativeness claim.

| mode | candidate | reference | block Brier gain | 95% interval | community RMSE candidate |
|---|---|---|---:|---|---:|
| annual | generic_graph | water | -0.001965 | -0.002935 to -0.001073 | 0.272846 |
| annual | donor_static | generic_graph | 0.000057 | -0.004598 to 0.004553 | 0.274017 |
| annual | donor_dynamic | donor_static | -0.000628 | -0.002241 to 0.001144 | 0.273654 |
| annual | neutral_exact | donor_dynamic | -0.000949 | -0.001825 to -0.000170 | 0.274500 |
| annual | boids | neutral_exact | -0.001367 | -0.003794 to 0.000720 | 0.279480 |
| annual | boids | donor_dynamic | -0.002315 | -0.004902 to -0.000232 | 0.279480 |
| annual | boids | generic_graph | -0.002886 | -0.008631 to 0.002981 | 0.279480 |
| annual | boids | water | -0.004852 | -0.010556 to 0.000834 | 0.279480 |
| annual | boids | boids_reverse | -0.000450 | -0.002446 to 0.001480 | 0.279480 |
| recent | generic_graph | water | -0.010771 | insufficient blocks | 0.288358 |
| recent | donor_static | generic_graph | -0.002565 | insufficient blocks | 0.291482 |
| recent | donor_dynamic | donor_static | 0.000472 | insufficient blocks | 0.293490 |
| recent | neutral_exact | donor_dynamic | -0.005172 | insufficient blocks | 0.298002 |
| recent | boids | neutral_exact | -0.000377 | insufficient blocks | 0.300693 |
| recent | boids | donor_dynamic | -0.005550 | insufficient blocks | 0.300693 |
| recent | boids | generic_graph | -0.007643 | insufficient blocks | 0.300693 |
| recent | boids | water | -0.018414 | insufficient blocks | 0.300693 |
| recent | boids | boids_reverse | 0.000960 | insufficient blocks | 0.300693 |

Annual donor-positive raw reappearance 478/1308 vs 517/2806 without recorded positive donor. Both groups have coobserved mapped sources; no positive observation is not true absence. Full boids is adverse against donor dynamic at species-risk level; community gain interval crosses zero. No support against water baseline. Leave-Palearctic-out point estimate adverse. Compact donor-only decomposition is exploratory, same support, not a fresh confirmatory test. Next gate: enlarge graph and continuous exposure coverage; explicitly account for donor observation gap and detection.

## Compact explanatory follow-up (exploratory, same data)

Run [52674205593](https://github.com/zuizui0223/suiiki/actions/runs/52674205593), success. Pair and species fixed effects, adjustment for past target frequency and recency, two-way block/species clustered interval; within-pair donor status variation required.

- annual, ALL: n=3642, 26 blocks, donor observed beta=0.091703, 95% CI 0.071410 to 0.111997.
- annual, Palearctic: n=938, 21 blocks, donor observed beta=0.099273, 95% CI 0.031132 to 0.167414.

Compact donor presence vs water/history comparator plus number of surveyed donor nodes:

| mode | split | region | blocks | Brier gain | 95% CI |
|---|---|---|---:|---:|---|
| annual | river_block | ALL | 28 | 0.000404 | -0.003785 to 0.004770 |
| annual | source | ALL | 9 | 0.004221 | insufficient blocks |
| annual | species_name | ALL | 180 | 0.002743 | -0.000506 to 0.005915 |
| annual | realm | Palearctic | 23 | 0.011715 | 0.000892 to 0.022471 |
| annual | realm | Nearctic | 2 | -0.004973 | insufficient blocks |
| annual | realm | Australasia | 3 | -0.001542 | insufficient blocks |
| recent | river_block | ALL | 9 | 0.002910 | insufficient blocks |
| recent | source | ALL | 7 | 0.000443 | insufficient blocks |
| recent | species_name | ALL | 150 | 0.003022 | -0.000142 to 0.006065 |
| recent | realm | Nearctic | 1 | 0.001118 | insufficient blocks |
| recent | realm | Palearctic | 5 | 0.004523 | insufficient blocks |
| recent | realm | Australasia | 3 | -0.001098 | insufficient blocks |

Annual strict Palearctic transfer positive for observed donor status, Brier 0.190624 to 0.181059, but annual global river-block gain uncertain. Compact boids remains adverse vs dynamic (gain -0.001917, CI -0.003744 to -0.000499). These secondary comparisons were specified after seeing full-model results; require independent confirmation. Source occurrence supports spatial community correspondence, not confirmed migration.
