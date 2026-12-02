# Independent 126-site order test: result receipt and post-holdout decomposition

## Frozen results (2026-12-02)
Original code commit c72e15b, raw result run [46825548207](https://github.com/zuizui0223/suiiki/actions/runs/46825548207). All 42 data shards succeeded; aggregate job failed because NumPy was not installed. Recovery commit 006923f, [run 46834710085](https://github.com/zuizui0223/suiiki/actions/runs/46834710085), ran the identical frozen summarizer on original artifacts and verified 126 unique reported sites. No raster rerun or endpoint change.

125 eligible sites (500 windows); lake ID 955 had insufficient anchors. All six continents represented (21 each, South America 20); 44 sites with guaranteed ordered reach, 45 with guaranteed pooled reach, 8 with robust pooled-but-not-ordered gap (9 windows).

| reference/panel | eligible sites / windows | facilitated sites | inhibited sites | both | facilitated pair-windows | inhibited pair-windows |
|---|---:|---:|---:|---:|---:|---:|
| all 23, all, unlimited | 125 / 500 | 2 | 5 | 0 | 4 | 38 |
| all 23, all, 4 km | 125 / 500 | 10 | 17 | 9 | 60 | 81 |
| block swap, all, 4 km | 125 / 500 | 7 | 14 | 6 | 43 | 45 |
| matched, all, unlimited | 44 / 129 | 0 | 2 | 0 | 0 | 7 |
| matched, all, 4 km | 44 / 129 | 5 | 9 | 5 | 26 | 37 |
| matched, training-connected, 4 km | 41 / 122 | 5 | 8 | 5 | 26 | 35 |

These are lower-bound certificates conditional on the declared coarse graph and missing-water completions. A pair-window count uses existence over alternatives, not separate permutation replicates. Under the 4 km cap, certified net signs relative to all 23 references: 5 positive and 12 negative windows; matched: 1 positive and 5 negative windows. Median known net difference zero. No pervasive sign or global prevalence claim. Both directions within a site may arise in distinct periods and alternative orders; cannot yet claim within-window or within-comparison rewiring. The budget is an analyst-defined structural opportunity threshold, not an animal movement speed.

## New descriptive decomposition (post-holdout; not an independent test)
Use complete directed pair records from the original artifacts; re-derive all reference sets and verify pair-union certificates against the frozen summary. For each individual alternative with fixed endpoints and same snapshots:
- G = observed lower capped minus alternative upper capped (certified gain).
- L = alternative lower capped minus observed upper capped (certified loss).
- Both G and L nonempty certifies replacement of reachable pair identities within the SAME comparison; min(|G|,|L|) is a conservative balanced replacement count.
- Intersect G and L with the common known-water unlimited reach set. Both nonempty then certifies that changes arise specifically under the finite distance budget (within these two structural models).
- A shared source or target among G and L certifies partner replacement for that endpoint. Reciprocal reversal requires A->B in G and B->A in L, implying both anchors are available at first and last in the known-water representations across the relevant paths; directional changes cannot be explained solely by fixed endpoint availability.
- Equal-count replacement requires total capped-reach count difference bounds collapse at zero plus G,L nonempty. Do not infer it from cancellation of known-only counts.
- Preserve all-23, two-month block swap, and exact original descriptor-matched reference (>=4 alternatives); do not tune thresholds. Summarize distinct sites/windows and comparisons separately; same site and permutation comparisons are not independent observations. No population or biological inference.
- Archive nonempty certificates and deterministic first witnesses with anchor coordinates. No new environmental extraction. This is exploratory decomposition of previously opened holdout, not a second confirmatory experiment.

## Remaining limitations
Ice, saltwater, actual hydrology and movement unvalidated; no probability-weighted or watershed-blocked population inference; 6-month windows and a single 4 km budget. Continuous-duration EOG envelope remains untested empirically. Prior 54-site mosaic errors not directly retested by successful held-out acquisitions. No basis for global prevalence or a claim that actual order optimizes connectivity.
