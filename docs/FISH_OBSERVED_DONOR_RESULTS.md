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
