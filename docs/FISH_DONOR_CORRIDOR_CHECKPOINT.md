# Expanded donor corridor / continuous water checkpoint

Successful frame job in run [52676871087](https://github.com/zuizui0223/suiiki/actions/runs/52676871087), at commit 3fd2defca31e034e660760b6bf4070d65c5ff3a5. Initial run 52676621099 reached graph build but failed at final summary due to loop variable shadowing; corrected and rerun. This document records frame, not completed satellite acquisition or predictive results.

Verified retained graph 6178118 reaches, 6160242 links, underlying basin-clipped RiverATLAS; 25,670 historical target pair candidates screened before donor qualification. 100-km river route cap and 0.15–25 km geographic donor proximity, distinct reaches only, same source/protocol/unit. 8075 pair-mode combinations, 33566 observed donor links, 20779 beyond four hops, maximum 33 hops. 4634 corridor reaches, 257268 reach-months, 83043 reused, 174225 new, 2802 tile-months. Annual window nine months after donor quarter, recent window three; not exact individual survey dates.

| mode | region | connected pairs | prior pairs | new pairs | fresh block pairs | blocks | historical risk rows |
|---|---|---:|---:|---:|---:|---:|---:|
| annual | Australasia | 883 | 59 | 824 | 52 | 8 | 3692 |
| annual | Nearctic | 698 | 216 | 482 | 117 | 7 | 8466 |
| annual | Neotropics | 86 | 45 | 41 | 2 | 2 | 2423 |
| annual | Palearctic | 4456 | 505 | 3951 | 876 | 67 | 13640 |
| recent | Australasia | 799 | 52 | 747 | 49 | 8 | 3209 |
| recent | Nearctic | 130 | 82 | 48 | 0 | 2 | 2826 |
| recent | Neotropics | 86 | 45 | 41 | 2 | 2 | 2423 |
| recent | Palearctic | 937 | 47 | 890 | 377 | 36 | 3583 |

Acquisition 48 shards, assemble only after all succeed. On successful workflow completion, continuous macro workflow triggers automatically (manual dispatch fallback). The follow-up compares water, generic graph, observed donor, static corridor, dynamic access, neutral probability and individual boids, on common coverage gate (65% known overall and 40% every month), excluding all training corridors sharing any reach with held-out corridors. Fresh block is relative to prior 1430-pair frame, not necessarily new to other analyses. Corridor-only networks exclude off-path refuges, movement opportunities hypothetical, no proof of actual passage.

## Acquisition follow-up and frozen mechanism audit

At the next checkpoint (2026-12-30), 38/48 acquisition shards had completed. Logs confirmed 2216/2216 tile-month attempts succeeded, yielding 138104 reach-tile-month observation rows, not necessarily unique reach-months or water detections. No completed shard had a failed file. Acquisition and assembly still running; no expanded prediction result yet.

Before expanded results were read, a conditional association audit was registered: [b418841c](https://github.com/zuizui0223/suiiki/commit/b418841cc384278de503f813bcf53b34e7bb4092), [ea90266a](https://github.com/zuizui0223/suiiki/commit/ea90266a5d22dd28e4e9fcdf68c72cd26e3931c7). It triggers after successful continuous macro transfer. Primary source-presence contrast adjusts for prior occurrence frequency and recency and pair/species fixed effects. Conditional positive-donor contrasts assess continuous path, reactivation, optimistic unknown-water bound, boids arrival given graph/neutral movement, and individual niche score given arrival. River blocks sharing any eligible corridor reach are merged for two-way corridor-cluster/species covariance; minimum ten clusters and ten species. Fresh-block subset and regional contrasts explicitly report insufficient support. Sparse projection fixture passed; local full regression not run (statsmodels absent locally); workflow installs pinned statsmodels. Association does not identify causal recolonization.
