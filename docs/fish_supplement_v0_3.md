# Supplementary Information
## The temporal architecture of aquatic habitats reveals distinct dimensions of freshwater fish diversity

Companion to manuscript v0.3, frozen analysis 52948705297 and figures/sensitivity 52950437219. Supplement v0.3, 2027-01-01. The manuscript focuses on the 361-basin static frame. The nested route timing results and context moderation are retained here as secondary analyses. All values are drawn from the existing frozen analyses.

### Supplementary Methods S1. Common support and observational units

The observational unit is the drainage basin, not a fish individual, reach-month, or replicate field survey. Native richness refers to an accumulated inventory. Shape metrics use a common nine-trait species set within each basin; the 4,083 unique species count refers to the broader 541-basin input, not a verified count in the 361 retained basins. Static and route models use identical rows within their own frame, and the route frame is a subset of the static frame.

| Frame | Total basins | Blocks | Early | Later | Later disjoint | Disjoint blocks |
|---|---:|---:|---:|---:|---:|---:|
| Static | 361 | 66 | 256 | 105 | 82 | 20 |
| Route | 206 | 51 | 141 | 65 | 48 | 12 |

The Palearctic has only two static basins. Realm-specific inference must not be interpreted as representative of every major freshwater region. Geographic tests use retrospective cohorts, with no shared blocks between training and test. The broader trait standardization and realm reference pools precede the splits, so the tests do not establish fully independent response construction. Months without valid satellite observations are excluded, not coded as dry.

### Supplementary Methods S2. Conditional sequence statistics

Let the observed state of a sampled location in month t be X(t), with values 0 (dry) or 1 (wet) only where a valid observation exists. Within each pixel-year, n is the number of valid months, k is the number in the focal state, and h is the number of specified months within that year. Under a uniform permutation of the n observed labels conditional on k, the chance that all h months are in the focal state is C(k,h)/C(n,h), zero if k<h. For windows spanning multiple years, multiply the corresponding year-specific probabilities. Windows containing a missing state are excluded. Sum expected all-state windows and divide by expected state-starting windows; this is a ratio of expected counts, not an expectation of a random ratio. Subtract it from the corresponding observed ratio. The excess statistics used in the synthesis are wet3_excess and dry6_excess. The annual counts and observation masks are unchanged in this expectation.

A six-wet-month year has the same annual amount whether its wet months form one uninterrupted spell or alternate with dry months. These schedules differ in conditional spell statistics. The conditional null is deliberately not a physical hydrological simulator; it isolates order relative to a random-label baseline. Calendar repeat excess instead subtracts the expectation of same-calendar-month agreement across year pairs, conditional on wet prevalence within each year. Lag-one continuity and lag-twelve recurrence summarize observed correlations among variable sampled pixels. These different temporal measures are not interchangeable.

### Supplementary Methods S3. Network and route indices

The stable-water reference is the mapped long-run occurrence >=90% class, not a measured fish refuge. Dynamic support is positive occurrence below 90%. Static isolation is the area-weighted fraction of mapped dynamic support lying more than 20 km from the stable class; graph distances follow undirected RiverATLAS downstream links, with reach-center approximate lengths. Disconnected origins count as far. Straight-line isolation is computed separately. Snap cutoff: 1.5 km; both classes must have >=50% mapped coverage. The graph is not direction-specific and does not include a full inventory of barriers or observed movement.

For qualified route paths, f(t) is the length-weighted wet fraction at route checkpoints and R(t) is the stable endpoint's wet indicator. Set G(t)=f(t)R(t). Let D(t) be the dynamic endpoint wet indicator on the jointly valid support. Observed opportunity is sum[D(t)G(t)] / sum[D(t)]. The count-preserving null is sum over years of k_y times mean(G_y), divided by sum of k_y, where k_y counts observed D=1 in that year on jointly valid months. This is the expectation if the endpoint wet labels are uniformly reassigned among the valid months in that year, keeping the paired route and stable-endpoint series G fixed; no Monte Carlo shuffling is required. Gate excess is observed minus expected opportunity. Only qualified paths are summarized. Synchronization does not demonstrate passage or recolonization.

### Supplementary Methods S4. Models and readouts

The following labels match the archived CSVs. Exact covariate names are preserved for reproducibility.

| Stage | Added variables relative to previous stage |
|---|---|
| M1_amount | log_area, abs_lat, bio1, bio4, bio15, log_river_density, stable_snap_coverage, dynamic_snap_coverage, low_precip, coverage, observed_fraction, within_pixel_variance, variable_draw_share, dry6_null, wet3_null, interannual_variance, mean_amount, mean_fraction |
| M2_time | recurrence, continuity, dry6_excess, wet3_excess, calendar_excess |
| M3_isolation | straight_far20, graph_far20 |
| M3i_interaction (static) | calendar_excess, dry6_excess and wet3_excess each interacted with graph_far20 |
| M4a_route_availability (route after M3) | path_wet_fraction, distance, static_path_access, log_gate_routes, gate_observed_share, dynamic_wet_rate, expected_opportunity |
| M4b_route_timing | gate_excess |
| M5_interaction (route) | three static interactions and three sequence-by-gate_excess interactions |

M1 includes climatic, geometric and observation covariates as well as marginal water-amount controls; it is an amount-centered model, not a univariate area model. The synthesis uses low_precip (rather than also including bio12), avoiding redundant transforms. The native-richness model with trait coverage is supplemented by an otherwise matched specification excluding coverage; this ratio depends on richness. Both are presented. OLS uses realm fixed effects and block-clustered t-based uncertainty. Effect predictors and responses use early-cohort scaling; interaction products are standardized after multiplication. Ridge models use training scaling and a common alpha of 10. Responses include log native and matched richness, all/locomotion/feeding FDis and SES, local NND SES, feeding redundancy and distinctiveness SES, and three direct standardized endpoint contrasts. The contrasts compare separately standardized values, not raw units.

Each focal Holm family is indexed by frame, model, outcome and scope in the synthesis; the separate coverage sensitivity correction uses its own recorded term family. Pointwise transfer intervals use paired block-level error differences and 1,999 resamples. They are not simultaneous intervals. For fewer than five blocks the interval is omitted. All result rows, including null and negative gains, remain in the supplementary tables.

### Supplementary Results S1. In-sample fit and geographic transfer

| Endpoint | Static M1 | Static M2 | Static M3 | Static M3i |
|---|---:|---:|---:|---:|
| Native richness | .664 | .671 | .677 | .686 |
| Matched richness | .626 | .635 | .641 | .652 |
| All FDis | .240 | .256 | .271 | .302 |
| Locomotion FDis | .255 | .285 | .304 | .331 |
| Feeding FDis | .210 | .223 | .238 | .258 |
| Local NND SES | .131 | .157 | .161 | .173 |

| Endpoint | Route M1 | Route M2 | Route M3 | Route M4a | Route M4b | Route M5 |
|---|---:|---:|---:|---:|---:|---:|
| Native richness | .600 | .622 | .627 | .638 | .640 | .663 |
| Matched richness | .584 | .610 | .615 | .626 | .628 | .653 |
| All FDis | .263 | .293 | .309 | .341 | .345 | .367 |
| Locomotion FDis | .288 | .332 | .347 | .382 | .384 | .403 |
| Feeding FDis | .250 | .297 | .317 | .352 | .356 | .378 |
| Local NND SES | .184 | .216 | .218 | .223 | .235 | .276 |

Nested fit is not itself a test of transfer. For native richness in the static disjoint test, M3 vs M1 improved MSE by 11.85% with coverage and 13.52% without coverage; M3 vs M2 improved by 7.23% without coverage. Omitting coverage retained the directional effects of continuity, wet3 excess and calendar-by-graph interaction. Dry6 excess vs richness-minus-locomotion changed from Holm p=.0548 in the expanded synthesis family to .0494 in the without-coverage sensitivity; this is a near-threshold finding, not a uniform large effect. In the route subset all-shape FDis benefited from M3 vs M2 (+6.37% without coverage). Additional timing did not consistently help; the with-coverage block CV comparison of M4b vs M4a worsened native richness MSE by 5.1%. 

### Supplementary Results S2. Realm transfer and contextual moderation

Within the static analysis, pointwise positive M2 vs M1 gains included Afrotropic all FDis (+10.2%) and richness-minus-locomotion (+10.0%), Australasia native richness (+8.5%), and Indo-Malay NND SES (+6.5%). M3 vs M1 included Indo-Malay NND SES (+7.7%) and Afrotropic richness-minus-locomotion (+12.1%). The route analysis included M2 vs M1 Indo-Malay feeding FDis (+16.3%) and M4b vs M1 Australasia native richness (+16.4%). The latter comparison includes all prior model stages and cannot isolate route timing. Full static and route comparisons (including positive and negative estimates) are preserved in Table S4.

The separate contextual moderation run (52946463788) involved 359 basins in 64 blocks (80 geographically disjoint later basins). Tested modifiers were low precipitation, precipitation seasonality, mean water amount, and local potential pool packing. No global added interaction survived Holm correction. Conditional estimates across the tested moderator levels retained their original direction for the three focal responses (wet3–NND, dry6–richness-minus-locomotion, calendar-by-isolation–feeding contrast); these are model-derived slopes, not independent replications. The limited geographic transfer of added modifiers supports retaining the simpler main synthesis rather than introducing a universal climate/pool mechanism.

### Supplementary tables (machine-readable, generated without refitting)

| Table | Content | Frozen artifact |
|---|---|---|
| S1 | Frame and geographical support | frames.csv; 18321674190 |
| S2 | All nested fits, including adjusted R² | fits.csv; 18321674190 |
| S3 | All conditional coefficients, CIs, nominal and adjusted p | effects.csv; 18321674190 |
| S4 | All paired transfer comparisons (including realms and block CV) | transfer.csv; 18321674190 |
| S5 | With/without-coverage coefficient sensitivity | coverage_effects.csv; 18324071082 |
| S6 | With/without-coverage transfer sensitivity | coverage_transfer.csv; 18324071082 |
| S7 | Contextual moderation estimates | effects.csv; 18321872542 |
| S8 | Contextual moderation slopes | slopes.csv; 18321872542 |
| S9 | Contextual moderation geographic transfer | transfer.csv; 18321872542 |

Original analysis panels and predictions remain in their source Actions artifacts rather than being re-published in the submission bundle. The package includes the nine tables unchanged, five revised main figures in PDF/PNG/SVG, the manuscript and evidence ledger, exact plotting and synthesis scripts, and a SHA-256 file inventory. The source artifacts have finite retention. This package is a reproducibility checkpoint, not a permanent public data deposit; original input redistribution terms and author metadata remain to be confirmed before submission.
