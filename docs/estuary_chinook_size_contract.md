# Chinook seasonal recovery: size structure, not inferred movement

## Question and evidence

The completed seasonal diagnostic (run 47738336597) found repeated opposite detection changes in Chinook salmon across three drought cycles. The USFWS DJFMP is explicitly a juvenile-salmon monitoring program (https://www.fws.gov/project/delta-juvenile-fish-monitoring-program). Seasonal habitat use, spawning/emergence, outmigration timing and size-dependent detection can plausibly contribute. The 2021 genetic assignment comparison (https://escholarship.org/uc/item/4dw946ww) and California DWR (https://water.ca.gov/News/Blog/2023/June-23/DWR-Uses-Genetic-Technology-to-Help-Identify-Endangered-Fish) establish limits of length-at-date run assignment. Do not use RaceByLength as independent evidence of genetic stock, or treat recorded FL as measured age or smolt status.

A new mechanistic diagnostic rather than more calendar tuning: on exactly the old matched sites and dates, partition all Chinook-positive sampling events by measured size of recorded fish. Use only the verified DJFMP archive (MD5/SHA-256 pinned) and frozen source-code CHN. Explicit fixed descriptive boundaries 70 and 100 in recorded FL units (usual fork-length millimetres in DJFMP; source labels preserved; no classification into exact life stages). Prior literature describes juvenile size variation around 70–100 mm; cutoff 70 primary and 100 sensitivity are analyst-defined rather than outcome selected. No raw records or author code executed or committed.

## Frozen support and additive analysis

Reconstruct the exact earlier event universe (SEIN gear code 1, regions 1–5, 1995–2017, station/date/time, all valid counts, frozen six-taxon bad-event rule) in one stream pass; require all previous event-frame counts identical. Positive CHN records with FL finite and >0 classified below/at-or-above cutoff; any positive record with missing/nonpositive length makes the event unknown. Other events split into small-only, large-only or mixed. Every positive event assigned to exactly one class, absent events excluded from positive classes but included in denominator. Record raw FL range/extremes and missingness; no unsupported sentinel imputation. MarkCode, StageCode and RaceByLength inventoried only. Use site sets, phase years and station-month support frozen in seasonal receipt; require all-size phase differences and state exactly reproduce its archived CHN estimates. No new estimation of earlier six-taxon outcomes. Primary three cycles with >=2 complete months per block; complete 12-month sensitivity only cycle 4. Same weights within and across all categories.

For each cutoff and block, compare pre, drought, recovery observed detection frequencies; exact additive identity: total change = sum of four exclusive category changes. The seasonal contrast is mean Jan–Apr and May–Aug recovery change minus Sep–Dec recovery change, partitioned into the same classes. Negative contributions retained; fractions can exceed unity or be negative. Report conditional event composition, missing-size component, size cutoff sensitivity and three-block equal-weight detection index. The latter is not annual abundance, true phenology, annual unique individuals, or standardized migration probability.

This is a post-result, selected species diagnostic on existing data, not independent confirmation. Size-specific detections can reflect population size, growth, migration timing, capture efficiency, changing hatchery releases and observer measurement practices. No survival, demographic compensation or actual movement inference without independent life-history/mark data. No p-values, new cutoff tuning, or claim of cross-system generality. If unknown size or all-size reconstruction fails, report the blocker rather than infer stage composition.

## Completed diagnostic, run 47765264288

All workflow steps succeeded. The exact 36,085-event, 51-station, 1995–2017 DJFMP frame was recovered, with 8,550 Chinook-positive events and 70,874 positive-count Chinook rows (not individuals). 1,217 positive rows had invalid/nonpositive FL; 1,198 positive events (14.0%) contained at least one such record, hence unknown-size event class. Positive recorded FL range 21–700; seven rows >200, four >300. All preserved. The 70-cutoff event classes are 4,630 small-only, 814 large-only, 1,908 mixed and 1,198 unknown; 100-cutoff classes 6,822, 100, 430, 1,198. Exact all-size drought/recovery contrasts and state matched all four evaluable archived panels, and every phase/change sums over disjoint classes.

Primary common-site results (seasonal contrast = mean Jan–Apr and May–Aug recovery change minus Sep–Dec recovery change; pp):

| Cycle | FL cutoff | Total | Small only | Mixed | Known small present fraction (small only + mixed) | Large only | Unknown |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | 70 | 13.26 | 2.46 | 7.23 | 73.0% | 1.29 | 2.29 |
| 3 | 100 | 13.26 | 9.62 | 0.78 | 78.4% | 0.57 | 2.29 |
| 4 | 70 | 13.94 | 4.91 | 6.12 | 79.1% | 1.76 | 1.15 |
| 4 | 100 | 13.94 | 12.12 | 0.26 | 88.8% | 0.41 | 1.15 |
| 5 | 70 | 18.27 | 7.27 | 9.73 | 93.1% | 1.63 | -0.36 |
| 5 | 100 | 18.27 | 17.59 | 0.59 | 99.5% | 0.45 | -0.36 |

At cutoff 70, the small-only class accounts for 18.5%, 35.2%, 39.8%; the mixed class supplies substantial additional contrast. At cutoff 100, small-only supplies 72.6%, 86.9%, 96.3%. Thus the **combined known-small-present event class** (small-only + mixed) supplies a majority under both boundaries in all three cycles. These are exact arithmetic contributions to detection-frequency differences, not percentages of fish, explained variance, or causal effects. Unknown-size contributions remain explicit, including negative values. Complete-12-month sensitivity (cycle 4 only, 11 stations) also supports majority contribution; not a three-cycle replication.

The three-block equal-weight all-size detection index returned to 104.4%, 78.6% and 89.0% of pre-drought levels across cycles 3–5; only the first restored. Strict cycle 4 sensitivity 74.4%. The index is not a full annual population census. In particular, the seasonal inversion is not evidence of pure redistribution at unchanged total abundance. Size classes are nested observations, can reflect catch multiplicity and detection, and do not identify cohort membership, age, natal origin or genetically confirmed runs. No individual movement or survival inferred. This selected-species diagnostic is not an independent replication of the seasonal result. Freeze boundaries and results; future generality requires independently sourced life-history data, not further threshold/season search in the same system. Full exact logged receipt: evidence/estuary_chinook_size_recovery_20261207.json.
