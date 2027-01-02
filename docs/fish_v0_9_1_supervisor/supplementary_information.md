# Supplementary Information — supervisor review v0.9.1

# Temporal habitat configuration reveals contrasting facets of freshwater fish diversity

Companion to manuscript v0.9.1 (supervisor review, 2 January 2027). Frozen synthesis 52948705297 and figures/sensitivity 52950437219; water remeasurement 53226471345 and paired audit 53267949399. The 361-basin static synthesis and its five figures remain unchanged. Secondary route/context analyses and the new matched-support remeasurement are documented below.

## Supplementary Methods S1. Common support and observational units

The observational unit is the drainage basin, not a fish individual, reach-month, or replicate field survey. Native richness refers to an accumulated inventory. Shape metrics use a common nine-trait species set within each basin; the 4,083 unique species count refers to the broader 541-basin input, not a verified count in the 361 retained basins. Static and route models use identical rows within their own frame, and the route frame is a subset of the static frame.

| **Frame** | **Total basins** | **Blocks** | **Early** | **Later** | **Later disjoint** | **Disjoint blocks** |
|-----------|------------------|------------|-----------|-----------|--------------------|---------------------|
| Static    | 361              | 66         | 256       | 105       | 82                 | 20                  |
| Route     | 206              | 51         | 141       | 65        | 48                 | 12                  |

The Palearctic has only two static basins. Realm-specific inference must not be interpreted as representative of every major freshwater region. Geographic tests use retrospective cohorts, with no shared blocks between training and test. The broader trait standardization and realm reference pools precede the splits, so the tests do not establish fully independent response construction. Months without valid satellite observations are excluded, not coded as dry.

## Supplementary Methods S2. Conditional sequence statistics

Let the observed state of a sampled location in month t be X(t), with values 0 (dry) or 1 (wet) only where a valid observation exists. Within each pixel-year, n is the number of valid months, k is the number in the focal state, and h is the number of specified months within that year. Under a uniform permutation of the n observed labels conditional on k, the chance that all h months are in the focal state is C(k,h)/C(n,h), zero if k\<h. For windows spanning multiple years, multiply the corresponding year-specific probabilities. Windows containing a missing state are excluded. Sum expected all-state windows and divide by expected state-starting windows; this is a ratio of expected counts, not an expectation of a random ratio. Subtract it from the corresponding observed ratio. The excess statistics used in the synthesis are wet3_excess and dry6_excess. The annual counts and observation masks are unchanged in this expectation.

A six-wet-month year has the same annual amount whether its wet months form one uninterrupted spell or alternate with dry months. These schedules differ in conditional spell statistics. The conditional null is deliberately not a physical hydrological simulator; it isolates order relative to a random-label baseline. Calendar repeat excess instead subtracts the expectation of same-calendar-month agreement across year pairs, conditional on wet prevalence within each year. Lag-one continuity and lag-twelve recurrence summarize observed correlations among variable sampled pixels. These different temporal measures are not interchangeable.

## Supplementary Methods S3. Network and route indices

The stable-water reference is the mapped long-run occurrence \>=90% class, not a measured fish refuge. Dynamic support is positive occurrence below 90%. Static isolation is the area-weighted fraction of mapped dynamic support lying more than 20 km from the stable class; graph distances follow undirected RiverATLAS downstream links, with reach-center approximate lengths. Disconnected origins count as far. Straight-line isolation is computed separately. Snap cutoff: 1.5 km; both classes must have \>=50% mapped coverage. The graph is not direction-specific and does not include a full inventory of barriers or observed movement.

For qualified route paths, f(t) is the length-weighted wet fraction at route checkpoints and R(t) is the stable endpoint's wet indicator. Set G(t)=f(t)R(t). Let D(t) be the dynamic endpoint wet indicator on the jointly valid support. Observed opportunity is sum\[D(t)G(t)\] / sum\[D(t)\]. The count-preserving null is sum over years of k_y times mean(G_y), divided by sum of k_y, where k_y counts observed D=1 in that year on jointly valid months. This is the expectation if the endpoint wet labels are uniformly reassigned among the valid months in that year, keeping the paired route and stable-endpoint series G fixed; no Monte Carlo shuffling is required. Gate excess is observed minus expected opportunity. Only qualified paths are summarized. Synchronization does not demonstrate passage or recolonization.

## Supplementary Methods S4. Models and readouts

The following labels match the archived CSVs. Exact covariate names are preserved for reproducibility.

| **Stage**                               | **Added variables relative to previous stage**                                                                                                                                                                                                                    |
|-----------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| M1_amount                               | log_area, abs_lat, bio1, bio4, bio15, log_river_density, stable_snap_coverage, dynamic_snap_coverage, low_precip, coverage, observed_fraction, within_pixel_variance, variable_draw_share, dry6_null, wet3_null, interannual_variance, mean_amount, mean_fraction |
| M2_time                                 | recurrence, continuity, dry6_excess, wet3_excess, calendar_excess                                                                                                                                                                                                 |
| M3_isolation                            | straight_far20, graph_far20                                                                                                                                                                                                                                       |
| M3i_interaction (static)                | calendar_excess, dry6_excess and wet3_excess each interacted with graph_far20                                                                                                                                                                                     |
| M4a_route_availability (route after M3) | path_wet_fraction, distance, static_path_access, log_gate_routes, gate_observed_share, dynamic_wet_rate, expected_opportunity                                                                                                                                     |
| M4b_route_timing                        | gate_excess                                                                                                                                                                                                                                                       |
| M5_interaction (route)                  | three static interactions and three sequence-by-gate_excess interactions                                                                                                                                                                                          |

M1 includes climatic, geometric and observation covariates as well as marginal water-amount controls; it is an amount-centered model, not a univariate area model. The synthesis uses low_precip (rather than also including bio12), avoiding redundant transforms. The native-richness model with trait coverage is supplemented by an otherwise matched specification excluding coverage; this ratio depends on richness. Both are presented. OLS uses realm fixed effects and block-clustered t-based uncertainty. Effect predictors and responses use early-cohort scaling; interaction products are standardized after multiplication. Ridge models use training scaling and a common alpha of 10. Responses include log native and matched richness, all/locomotion/feeding FDis and SES, local NND SES, feeding redundancy and distinctiveness SES, and three direct standardized endpoint contrasts. The contrasts compare separately standardized values, not raw units.

Each focal Holm family is indexed by frame, model, outcome and scope in the synthesis; the separate coverage sensitivity correction uses its own recorded term family. Pointwise transfer intervals use paired block-level error differences and 1,999 resamples. They are not simultaneous intervals. For fewer than five blocks the interval is omitted. All result rows, including null and negative gains, remain in the supplementary tables.

## Supplementary Methods S5. Water remeasurement and paired precision

Reconstructing the original 24 draws reproduced all 8,664 coarse sampling coordinates. A separate outcome-blind deterministic stream yielded 240 new draws per basin, sampled with replacement using the same area-weighted occurrence-positive support, then selecting native-pixel locations from within the coarse cells. Duplicate draws are retained in the estimator; distinct native pixels ranged from 136 to 240 at 240 draws (median 240). Draws 1–24, 25–48, …, 217–240 constitute the ten mutually disjoint index groups of 24 within the fresh sample. The first and second 96-draw groups use fresh draws 1–96 and 97–192, and the full 240 includes both. These are repeated environmental samples of the same faunas, not independent assemblages.

The 72 monthly observations used fixed native coordinates and validated raster grids. Historical 2019–2021 monthly rasters are from the JRC legacy VER5-0 mirror (https://data.source.coop/epoch/jrc-global-surface-water-monthly/tiles/); recent 2022–2024 rasters are JRC v1.5. A failed or unobserved month is excluded, not assigned a dry state. Only 1 (dry) and 2 (wet) are valid source values. The two windows differ in processing edition and observation completeness; the common occurrence-positive sampling support is derived through 2024. Consequently the comparison concerns robustness across observed periods and processing editions, not controlled sensor-specific or ecological temporal change.

For each basin, window and draw set of planned size n, retain draws with at least 12 observed states; require at least 12(n/24) such draws. Calendar means require at least 3(n/24) contributing draws per month, at least 24 supported months, and at least two supported years for each calendar month. Pooled lag-one and lag-twelve covariance across variable draws requires at least 6(n/24) draws and 36(n/24) valid lag pairs; a contributing draw has at least four pairs and nonzero variance in both lagged series. For each 2-, 3- and 6-month wet/dry spell summary, require at least 12(n/24) qualifying windows and 3(n/24) contributing draws of each state. These are the original 24-draw support floors scaled proportionally with sampling intensity. Use the same calendar-weighted mean fraction, annual-null spell expectations, interannual and within-pixel variation, variable-draw share, observed fraction, lag recurrence and continuity, wet3 and dry6 excess and calendar repeat excess in the frozen M3/M3i specifications.

For each draw intensity, compare archived, recent and historical exposures using the original early-cohort (n=256) predictor and response scaling, then repeat with remeasured early exposure scaling while keeping original response scales. The primary paired support consists of basin IDs qualifying in both periods; the common-intensity support is the intersection across the first 24 and 96 fresh groups and full 240, both periods (224 basins). Geographic blocks, realm fixed effects, static isolation, long-term amount and all fish data are unchanged. The direct coefficient-change audit reconstructs each marginal OLS estimate and cluster-robust interval and uses the difference of block-cluster influence scores for the coefficient pairs, with the finite-sample covariance factor G/(G−1) × (N−1)/(N−K), t-based 95% intervals at G−1 degrees of freedom and Holm correction across six focal contrasts per pair. This paired covariance accounts for the shared faunas. Nonsignificance of a coefficient difference is not an equivalence test.

## Supplementary Methods S6. Collinearity and reduced temporal models

For each fixed-support exposure set, the full design matrices and standardized fish responses were reconstructed with the original early-cohort scaling, realm indicators and geographical blocks. We verified the original and matched 240-draw full-model point estimates and 95% intervals against the archived focal table to numerical tolerance 10⁻⁸. VIF uses all other design columns including realm, with an intercept. Pairwise Pearson correlations use the twelve water descriptors and long-term water amount. Classical coefficient variance is residual mean square × VIF / centered predictor sum of squares; the ratio of the clustered and classical standard errors quantifies the additional covariance structure. A change in block-cluster width is therefore not attributable uniquely to VIF.

Nested specification 1 (one-time) retains the focal timing term and all original baseline and isolation covariates; for the feeding interaction, retain the focal interaction and both main effects, removing the nonfocal interactions. Specification 2 (core one-time) additionally removes within-pixel and interannual variance, variable draw share, and the two annual-null spell expectations except the null for the tested spell. Specification 3 (two-timing) retains the original baseline controls and isolation terms, but only dry6 and calendar repeat among timing terms, with calendar × graph isolation only for the feeding endpoint. All choices were made as fixed sensitivity specifications, not selected separately by significance; the design is retrospective. Full output reports cluster t intervals, raw P and within-specification Holm P across six focal tests (two for the two-timing specification).

## Supplementary Results S1. In-sample fit and geographic transfer

| **Endpoint**     | **Static M1** | **Static M2** | **Static M3** | **Static M3i** |
|------------------|---------------|---------------|---------------|----------------|
| Native richness  | .664          | .671          | .677          | .686           |
| Matched richness | .626          | .635          | .641          | .652           |
| All FDis         | .240          | .256          | .271          | .302           |
| Locomotion FDis  | .255          | .285          | .304          | .331           |
| Feeding FDis     | .210          | .223          | .238          | .258           |
| Local NND SES    | .131          | .157          | .161          | .173           |

| **Endpoint**     | **Route M1** | **Route M2** | **Route M3** | **Route M4a** | **Route M4b** | **Route M5** |
|------------------|--------------|--------------|--------------|---------------|---------------|--------------|
| Native richness  | .600         | .622         | .627         | .638          | .640          | .663         |
| Matched richness | .584         | .610         | .615         | .626          | .628          | .653         |
| All FDis         | .263         | .293         | .309         | .341          | .345          | .367         |
| Locomotion FDis  | .288         | .332         | .347         | .382          | .384          | .403         |
| Feeding FDis     | .250         | .297         | .317         | .352          | .356          | .378         |
| Local NND SES    | .184         | .216         | .218         | .223          | .235          | .276         |

Nested fit is not itself a test of transfer. For native richness in the static disjoint test, M3 vs M1 improved MSE by 11.85% with coverage and 13.52% without coverage; M3 vs M2 improved by 7.23% without coverage. Omitting coverage retained the directional effects of continuity, wet3 excess and calendar-by-graph interaction. Dry6 excess vs richness-minus-locomotion changed from Holm p=.0548 in the expanded synthesis family to .0494 in the without-coverage sensitivity; this is a near-threshold finding, not a uniform large effect. In the route subset all-shape FDis benefited from M3 vs M2 (+6.37% without coverage). Additional timing did not consistently help; the with-coverage block CV comparison of M4b vs M4a worsened native richness MSE by 5.1%.

## Supplementary Results S2. Realm transfer and contextual moderation

Within the static analysis, pointwise positive M2 vs M1 gains included Afrotropic all FDis (+10.2%) and richness-minus-locomotion (+10.0%), Australasia native richness (+8.5%), and Indo-Malay NND SES (+6.5%). M3 vs M1 included Indo-Malay NND SES (+7.7%) and Afrotropic richness-minus-locomotion (+12.1%). The route analysis included M2 vs M1 Indo-Malay feeding FDis (+16.3%) and M4b vs M1 Australasia native richness (+16.4%). The latter comparison includes all prior model stages and cannot isolate route timing. Full static and route comparisons (including positive and negative estimates) are preserved in Table S4.

The separate contextual moderation run (52946463788) involved 359 basins in 64 blocks (80 geographically disjoint later basins). Tested modifiers were low precipitation, precipitation seasonality, mean water amount, and local potential pool packing. No global added interaction survived Holm correction. Conditional estimates across the tested moderator levels retained their original direction for the three focal responses (wet3–NND, dry6–richness-minus-locomotion, calendar-by-isolation–feeding contrast); these are model-derived slopes, not independent replications. The limited geographic transfer of added modifiers supports retaining the simpler main synthesis rather than introducing a universal climate/pool mechanism.

## Supplementary Results S3. Spatial and temporal remeasurement

All 24 acquisition shards, 91 tiles and 6,552 tile-month requests succeeded; all 95,304 planned draw IDs returned. Of 6,861,888 point-month states, 5,659,599 were observed (2,693,184 historical, 78.50%; 2,966,415 recent, 86.46%). Recalculation from the full original archive reproduced each of the twelve dynamic descriptors to numerical precision. Reacquisition of the original 24-draw recent series qualified all 361 basins; its coefficients differed from archived values by less than 0.0005. The 240-draw support floors qualified 272 basins in the earlier window and 330 in the recent window, with 260 (59 blocks) qualifying in both. Historical calendar coverage was the main cause of attrition (63/89 failures), followed by lag and spell support; recent failures were 10 calendar, 18 lag and 3 spell (Table S10).

**Table S10. Qualified basins by draw group and period**

| **Draw group** | **2019–21** | **2022–24** | **Both periods** |
|----------------|-------------|-------------|------------------|
| Original 24    | 262         | 361         | 262              |
| Fresh 24 / 01  | 261         | 309         | 243              |
| Fresh 24 / 02  | 261         | 322         | 248              |
| Fresh 24 / 03  | 255         | 321         | 241              |
| Fresh 24 / 04  | 260         | 313         | 238              |
| Fresh 24 / 05  | 264         | 318         | 243              |
| Fresh 24 / 06  | 261         | 326         | 246              |
| Fresh 24 / 07  | 265         | 321         | 248              |
| Fresh 24 / 08  | 262         | 321         | 241              |
| Fresh 24 / 09  | 262         | 316         | 238              |
| Fresh 24 / 10  | 258         | 317         | 240              |
| Fresh 96 / 01  | 268         | 324         | 251              |
| Fresh 96 / 02  | 274         | 332         | 260              |
| Fresh 240      | 272         | 330         | 260              |

The shared 260-basin fresh-240 intersection gives the direct matched comparison with the original water exposure. All six coefficients retain the original direction (Fig. S1; Table S11), as do the remeasured-early-scaled alternatives. For the full set of available 330 recent basins, wet3–NND SES was −0.285 \[−0.545, −0.025\] (nominal P=.032; Holm=.289), calendar-by-isolation −0.425 \[−0.615, −0.236\] (Holm=.0004). For the 272 available historical basins, wet3–all FDis was −0.407 \[−0.806, −0.007\] (nominal P=.046; Holm=.416) and dry6 richness-minus-locomotion +0.205 \[0.017, 0.393\] (nominal P=.033; Holm=.299). All remaining effects, alternate scaling and available-period fits are retained in the machine-readable output.

![Supplementary Figure 1](si_media/media/image1.png)

Fig. S1. Fixed-support water remeasurement across nonoverlapping periods. Standardized coefficients and nominal 95% block-cluster intervals for the original exposure and 240 fresh draws in both windows on exactly the same 260 basins (59 blocks), with original predictor and response scaling. Dashed line denotes zero. Signs agree for all six focal associations; the intervals reflect varying precision.

**Table S11. Original versus 240 fresh draws, matched 260 basins**

<table>
<colgroup>
<col style="width: 35%" />
<col style="width: 21%" />
<col style="width: 21%" />
<col style="width: 21%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Association</strong></th>
<th><strong>Original 24</strong></th>
<th><strong>240, 2019–21</strong></th>
<th><strong>240, 2022–24</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Wet3 → nearest-neighbour distance SES</td>
<td>−0.165 [−0.343, +0.014]<br />
P(adj)=0.563</td>
<td>−0.401 [−0.815, +0.013]<br />
P(adj)=0.515</td>
<td>−0.175 [−0.532, +0.181]<br />
P(adj)=1.000</td>
</tr>
<tr class="even">
<td>Wet3 → all-shape FDis</td>
<td>−0.233 [−0.457, −0.010]<br />
P(adj)=0.372</td>
<td>−0.388 [−0.796, +0.020]<br />
P(adj)=0.556</td>
<td>−0.212 [−0.687, +0.263]<br />
P(adj)=1.000</td>
</tr>
<tr class="odd">
<td>Continuity → locomotion FDis</td>
<td>+0.181 [−0.056, +0.417]<br />
P(adj)=0.921</td>
<td>+0.153 [−0.196, +0.503]<br />
P(adj)=1.000</td>
<td>+0.047 [−0.331, +0.425]<br />
P(adj)=1.000</td>
</tr>
<tr class="even">
<td>Continuity → locomotion − feeding FDis</td>
<td>+0.308 [−0.043, +0.660]<br />
P(adj)=0.506</td>
<td>+0.073 [−0.300, +0.446]<br />
P(adj)=1.000</td>
<td>+0.315 [−0.129, +0.760]<br />
P(adj)=1.000</td>
</tr>
<tr class="odd">
<td>Dry6 → richness − locomotion FDis</td>
<td>+0.290 [+0.045, +0.535]<br />
P(adj)=0.168</td>
<td>+0.216 [+0.031, +0.402]<br />
P(adj)=0.208</td>
<td>+0.398 [−0.047, +0.844]<br />
P(adj)=0.629</td>
</tr>
<tr class="even">
<td>Calendar repeat × isolation → feeding redundancy − distinctiveness</td>
<td>−0.281 [−0.440, −0.121]<br />
P(adj)=0.010</td>
<td>−0.235 [−0.526, +0.057]<br />
P(adj)=1.000</td>
<td>−0.413 [−0.680, −0.147]<br />
P(adj)=0.035</td>
</tr>
</tbody>
</table>

All entries use the frozen predictor scale. Brackets are nominal 95% intervals; P(adj) is the Holm-adjusted P value in the original model term family, not a correction across the six displayed rows.

**Table S12a. Common-intensity comparison, 2019–2021 (224 basins)**

| **Association**                                                    | **Fresh 24**              | **Fresh 96**              | **Fresh 240**             |
|--------------------------------------------------------------------|---------------------------|---------------------------|---------------------------|
| Wet3 → nearest-neighbour distance SES                              | −0.268 \[−0.519, −0.017\] | −0.605 \[−0.974, −0.235\] | −0.518 \[−0.933, −0.102\] |
| Wet3 → all-shape FDis                                              | −0.219 \[−0.516, +0.078\] | −0.552 \[−0.949, −0.156\] | −0.501 \[−0.955, −0.048\] |
| Continuity → locomotion FDis                                       | +0.157 \[−0.074, +0.388\] | +0.354 \[+0.013, +0.696\] | +0.282 \[−0.118, +0.682\] |
| Continuity → locomotion − feeding FDis                             | −0.086 \[−0.423, +0.252\] | +0.029 \[−0.361, +0.419\] | +0.050 \[−0.387, +0.486\] |
| Dry6 → richness − locomotion FDis                                  | +0.006 \[−0.227, +0.239\] | +0.162 \[−0.066, +0.390\] | +0.189 \[−0.033, +0.410\] |
| Calendar repeat × isolation → feeding redundancy − distinctiveness | −0.150 \[−0.431, +0.131\] | −0.253 \[−0.556, +0.049\] | −0.249 \[−0.546, +0.049\] |

**Table S12b. Common-intensity comparison, 2022–2024 (224 basins)**

| **Association**                                                    | **Fresh 24**              | **Fresh 96**              | **Fresh 240**             |
|--------------------------------------------------------------------|---------------------------|---------------------------|---------------------------|
| Wet3 → nearest-neighbour distance SES                              | −0.185 \[−0.455, +0.085\] | −0.295 \[−0.643, +0.054\] | −0.223 \[−0.628, +0.181\] |
| Wet3 → all-shape FDis                                              | +0.019 \[−0.346, +0.385\] | −0.264 \[−0.777, +0.249\] | −0.289 \[−0.849, +0.271\] |
| Continuity → locomotion FDis                                       | −0.159 \[−0.480, +0.162\] | +0.018 \[−0.397, +0.433\] | +0.045 \[−0.408, +0.499\] |
| Continuity → locomotion − feeding FDis                             | −0.002 \[−0.331, +0.326\] | +0.108 \[−0.325, +0.541\] | +0.188 \[−0.353, +0.729\] |
| Dry6 → richness − locomotion FDis                                  | +0.060 \[−0.216, +0.336\] | +0.280 \[−0.158, +0.719\] | +0.398 \[−0.104, +0.901\] |
| Calendar repeat × isolation → feeding redundancy − distinctiveness | −0.269 \[−0.527, −0.012\] | −0.447 \[−0.697, −0.198\] | −0.478 \[−0.754, −0.202\] |

For identical 224-basin support across both periods and all three intensities (54 geographic blocks), first-96 and full-240 estimated all six directions consistently. On this support, the original exposure coefficients are wet3–NND −0.164, wet3–all FDis −0.229, continuity–locomotion +0.070, continuity locomotion-minus-feeding +0.125, dry6 richness-minus-locomotion +0.217, and calendar × isolation feeding redundancy-minus-distinctiveness −0.331. The smaller 24-draw samples exhibited more sign variability, and the first 96 group on its own 251-basin paired support has a small negative historical locomotion-minus-feeding contrast (−0.035); the second 96 group supports the original six signs in both periods.

**Table S13. Ten fresh 24-draw groups, paired support within each group**

<table>
<colgroup>
<col style="width: 33%" />
<col style="width: 11%" />
<col style="width: 21%" />
<col style="width: 11%" />
<col style="width: 21%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Association</strong></th>
<th><strong>Earlier same sign</strong></th>
<th><strong>Earlier median [range]</strong></th>
<th><strong>Recent same sign</strong></th>
<th><strong>Recent median [range]</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Wet3 → nearest-neighbour distance SES</td>
<td>10/10</td>
<td>−0.202<br />
[−0.307, −0.073]</td>
<td>9/10</td>
<td>−0.141<br />
[−0.268, +0.221]</td>
</tr>
<tr class="even">
<td>Wet3 → all-shape FDis</td>
<td>10/10</td>
<td>−0.189<br />
[−0.258, −0.065]</td>
<td>9/10</td>
<td>−0.096<br />
[−0.183, +0.205]</td>
</tr>
<tr class="odd">
<td>Continuity → locomotion FDis</td>
<td>9/10</td>
<td>+0.056<br />
[−0.037, +0.224]</td>
<td>6/10</td>
<td>+0.040<br />
[−0.193, +0.198]</td>
</tr>
<tr class="even">
<td>Continuity → locomotion − feeding FDis</td>
<td>8/10</td>
<td>+0.063<br />
[−0.120, +0.173]</td>
<td>8/10</td>
<td>+0.095<br />
[−0.052, +0.358]</td>
</tr>
<tr class="odd">
<td>Dry6 → richness − locomotion FDis</td>
<td>9/10</td>
<td>+0.098<br />
[−0.027, +0.229]</td>
<td>10/10</td>
<td>+0.139<br />
[+0.075, +0.291]</td>
</tr>
<tr class="even">
<td>Calendar repeat × isolation → feeding redundancy − distinctiveness</td>
<td>10/10</td>
<td>−0.208<br />
[−0.360, −0.095]</td>
<td>10/10</td>
<td>−0.308<br />
[−0.470, −0.194]</td>
</tr>
</tbody>
</table>

These are distributions of point estimates on each group's paired-period basins (median n=242), not ten independent biological replications. Ranges are not confidence intervals.

**Table S14. Direct coefficient differences on matched 260 basins**

| **Association**                                                    | **Earlier 240 − original** | **Recent 240 − original** | **Earlier − recent 240**  |
|--------------------------------------------------------------------|----------------------------|---------------------------|---------------------------|
| Wet3 → nearest-neighbour distance SES                              | −0.236 \[−0.624, +0.152\]  | −0.011 \[−0.338, +0.317\] | −0.226 \[−0.670, +0.218\] |
| Wet3 → all-shape FDis                                              | −0.155 \[−0.509, +0.199\]  | +0.021 \[−0.370, +0.412\] | −0.176 \[−0.626, +0.274\] |
| Continuity → locomotion FDis                                       | −0.027 \[−0.419, +0.364\]  | −0.134 \[−0.508, +0.241\] | +0.106 \[−0.179, +0.392\] |
| Continuity → locomotion − feeding FDis                             | −0.235 \[−0.624, +0.153\]  | +0.007 \[−0.361, +0.375\] | −0.242 \[−0.721, +0.236\] |
| Dry6 → richness − locomotion FDis                                  | −0.074 \[−0.323, +0.175\]  | +0.108 \[−0.237, +0.453\] | −0.182 \[−0.572, +0.208\] |
| Calendar repeat × isolation → feeding redundancy − distinctiveness | +0.046 \[−0.275, +0.368\]  | −0.132 \[−0.342, +0.077\] | +0.179 \[−0.178, +0.535\] |

All paired 240 coefficient-change intervals include zero (Holm P=1 for each displayed comparison). The six 96-to-240 contrasts on common 224-basin support also include zero in each period. Within the 2019–2021 common support, the first 24-to-first 96 contrast for wet3–NND was −0.337 \[−0.590, −0.084\] and for wet3–all FDis −0.334 \[−0.578, −0.090\] (Holm P≈.050 for both). This is a follow-up diagnostic on a particular draw sequence rather than independent confirmation of a difference between intensities; no equivalence margin was tested.

**Table S15. Precision: disjoint-index draw-group differences**

| **Period** | **Descriptor**         | **n** | **24 vs 24 RMSE** | **96 vs 96 RMSE** | **Reduction** |
|------------|------------------------|-------|-------------------|-------------------|---------------|
| 2019-21    | Wet3 excess            | 230   | 0.0498            | 0.0238            | 52.1%         |
| 2019-21    | Dry6 excess            | 230   | 0.0670            | 0.0343            | 48.7%         |
| 2019-21    | Continuity             | 230   | 0.1285            | 0.0632            | 50.8%         |
| 2019-21    | Calendar repeat excess | 230   | 0.0215            | 0.0117            | 45.7%         |
| 2022-24    | Wet3 excess            | 287   | 0.0513            | 0.0245            | 52.3%         |
| 2022-24    | Dry6 excess            | 287   | 0.0641            | 0.0296            | 53.8%         |
| 2022-24    | Continuity             | 287   | 0.1300            | 0.0583            | 55.2%         |
| 2022-24    | Calendar repeat excess | 287   | 0.0250            | 0.0117            | 53.1%         |

Comparisons use identical qualified basins for both draw intensities within each era. RMSE is divergence between two environmental samples, not error relative to a known truth. An all-ten 24-draw pairwise sensitivity on 169 historical and 218 recent common basins gives reductions of 47.4–55.0%. Paired 240-draw descriptor agreement across periods was Spearman ρ=.945 for mean water fraction, .784 for wet3 excess, .710 for dry6 excess, .869 for continuity and .755 for calendar repeat excess. Geographic and satellite-processing differences in observational coverage remain relevant.

## Supplementary Results S4. Collinearity and reduced temporal models

VIF is greater for several of the informative water descriptors at higher sampling density. For example, calendar excess and lag-twelve recurrence are strongly correlated in the recent 240-draw sample (Pearson r=.836); wet3 excess correlates negatively with its count-preserving null (r=−.708), and continuity with wet3 excess (r=.621). The matched archived versus recent 240-draw standard-error ratios are 2.00 for wet3–NND, 2.12 for wet3–all FDis, 1.60 for continuity–locomotion, 1.26 for continuity–difference, 1.82 for dry6 contrast and 1.67 for calendar-by-isolation. The VIF, descriptor spread and cluster multiplier changes in Table S16 demonstrate that increased collinearity explains part, but not all, of the reduced precision. Matched sample size alone cannot explain these changes.

**Table S16. Full-model VIF / predictor SD / cluster multiplier / clustered SE on the same 260 basins**

| **Association**                                             | **Original 24**            | **240, 2019–21**           | **240, 2022–24**           |
|-------------------------------------------------------------|----------------------------|----------------------------|----------------------------|
| Dry6 → richness − locomotion                                | 2.71 / 0.85 / 1.12 / 0.122 | 2.65 / 0.82 / 0.81 / 0.093 | 4.27 / 0.70 / 1.32 / 0.223 |
| Calendar × isolation → feeding redundancy − distinctiveness | 1.62 / 0.99 / 0.70 / 0.080 | 1.55 / 0.83 / 1.08 / 0.146 | 2.20 / 0.83 / 0.84 / 0.133 |
| Wet3 → NND SES                                              | 4.15 / 0.92 / 0.68 / 0.089 | 5.06 / 0.80 / 1.23 / 0.207 | 8.25 / 0.79 / 0.81 / 0.178 |
| Wet3 → all-shape FDis                                       | 4.15 / 0.92 / 0.83 / 0.112 | 5.06 / 0.80 / 1.18 / 0.204 | 8.25 / 0.79 / 1.07 / 0.237 |
| Continuity → locomotion FDis                                | 5.36 / 0.98 / 0.91 / 0.118 | 7.86 / 0.92 / 1.03 / 0.175 | 9.74 / 0.88 / 0.95 / 0.189 |
| Continuity → locomotion − feeding                           | 5.36 / 0.98 / 1.17 / 0.176 | 7.86 / 0.92 / 0.96 / 0.187 | 9.74 / 0.88 / 0.98 / 0.222 |

SD is measured on the frozen standardization scale; cluster multiplier is clustered SE divided by classical SE. All values are outcome-specific except VIF and SD. Full design VIFs and correlations are available in the companion audit.

**Table S17a. Six focal associations under reduced adjustment (original exposure; 260 basins)**

<table>
<colgroup>
<col style="width: 34%" />
<col style="width: 21%" />
<col style="width: 21%" />
<col style="width: 21%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Association</strong></th>
<th><strong>Full</strong></th>
<th><strong>One-time</strong></th>
<th><strong>Core one-time</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Dry6 → richness − locomotion</td>
<td>+0.290 [+0.045, +0.535]<br />
VIF 2.71; P 0.021</td>
<td>+0.270 [+0.070, +0.470]<br />
VIF 2.04; P 0.009</td>
<td>+0.252 [+0.055, +0.448]<br />
VIF 1.98; P 0.013</td>
</tr>
<tr class="even">
<td>Calendar × isolation → feeding redundancy − distinctiveness</td>
<td>−0.281 [−0.440, −0.121]<br />
VIF 1.62; P 0.00084</td>
<td>−0.232 [−0.382, −0.083]<br />
VIF 1.16; P 0.003</td>
<td>−0.197 [−0.329, −0.065]<br />
VIF 1.14; P 0.004</td>
</tr>
<tr class="odd">
<td>Wet3 → NND SES</td>
<td>−0.165 [−0.343, +0.014]<br />
VIF 4.15; P 0.070</td>
<td>−0.086 [−0.246, +0.073]<br />
VIF 2.96; P 0.285</td>
<td>−0.084 [−0.262, +0.094]<br />
VIF 2.54; P 0.351</td>
</tr>
<tr class="even">
<td>Wet3 → all-shape FDis</td>
<td>−0.233 [−0.457, −0.010]<br />
VIF 4.15; P 0.041</td>
<td>−0.191 [−0.391, +0.008]<br />
VIF 2.96; P 0.060</td>
<td>−0.191 [−0.408, +0.025]<br />
VIF 2.54; P 0.083</td>
</tr>
<tr class="odd">
<td>Continuity → locomotion FDis</td>
<td>+0.181 [−0.056, +0.417]<br />
VIF 5.36; P 0.132</td>
<td>−0.002 [−0.146, +0.141]<br />
VIF 2.71; P 0.972</td>
<td>−0.046 [−0.190, +0.098]<br />
VIF 1.78; P 0.523</td>
</tr>
<tr class="even">
<td>Continuity → locomotion − feeding</td>
<td>+0.308 [−0.043, +0.660]<br />
VIF 5.36; P 0.084</td>
<td>+0.118 [−0.135, +0.371]<br />
VIF 2.71; P 0.355</td>
<td>+0.099 [−0.140, +0.337]<br />
VIF 1.78; P 0.411</td>
</tr>
</tbody>
</table>

**Table S17b. Six focal associations under reduced adjustment (2019–2021, 240 draws; 260 basins)**

<table>
<colgroup>
<col style="width: 34%" />
<col style="width: 21%" />
<col style="width: 21%" />
<col style="width: 21%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Association</strong></th>
<th><strong>Full</strong></th>
<th><strong>One-time</strong></th>
<th><strong>Core one-time</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Dry6 → richness − locomotion</td>
<td>+0.216 [+0.031, +0.402]<br />
VIF 2.65; P 0.023</td>
<td>+0.206 [+0.028, +0.384]<br />
VIF 2.22; P 0.024</td>
<td>+0.200 [+0.025, +0.374]<br />
VIF 2.13; P 0.026</td>
</tr>
<tr class="even">
<td>Calendar × isolation → feeding redundancy − distinctiveness</td>
<td>−0.235 [−0.526, +0.057]<br />
VIF 1.55; P 0.113</td>
<td>−0.260 [−0.530, +0.009]<br />
VIF 1.22; P 0.058</td>
<td>−0.231 [−0.462, +0.001]<br />
VIF 1.17; P 0.051</td>
</tr>
<tr class="odd">
<td>Wet3 → NND SES</td>
<td>−0.401 [−0.815, +0.013]<br />
VIF 5.06; P 0.057</td>
<td>−0.307 [−0.595, −0.019]<br />
VIF 3.20; P 0.037</td>
<td>−0.244 [−0.514, +0.027]<br />
VIF 2.72; P 0.077</td>
</tr>
<tr class="even">
<td>Wet3 → all-shape FDis</td>
<td>−0.388 [−0.796, +0.020]<br />
VIF 5.06; P 0.062</td>
<td>−0.265 [−0.545, +0.016]<br />
VIF 3.20; P 0.064</td>
<td>−0.253 [−0.531, +0.026]<br />
VIF 2.72; P 0.074</td>
</tr>
<tr class="odd">
<td>Continuity → locomotion FDis</td>
<td>+0.153 [−0.196, +0.503]<br />
VIF 7.86; P 0.383</td>
<td>+0.016 [−0.204, +0.236]<br />
VIF 3.40; P 0.885</td>
<td>−0.022 [−0.196, +0.152]<br />
VIF 2.11; P 0.803</td>
</tr>
<tr class="even">
<td>Continuity → locomotion − feeding</td>
<td>+0.073 [−0.300, +0.446]<br />
VIF 7.86; P 0.697</td>
<td>+0.044 [−0.228, +0.317]<br />
VIF 3.40; P 0.745</td>
<td>+0.052 [−0.164, +0.268]<br />
VIF 2.11; P 0.631</td>
</tr>
</tbody>
</table>

**Table S17c. Six focal associations under reduced adjustment (2022–2024, 240 draws; 260 basins)**

<table>
<colgroup>
<col style="width: 34%" />
<col style="width: 21%" />
<col style="width: 21%" />
<col style="width: 21%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Association</strong></th>
<th><strong>Full</strong></th>
<th><strong>One-time</strong></th>
<th><strong>Core one-time</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Dry6 → richness − locomotion</td>
<td>+0.398 [−0.047, +0.844]<br />
VIF 4.27; P 0.079</td>
<td>+0.323 [+0.006, +0.640]<br />
VIF 2.78; P 0.046</td>
<td>+0.264 [−0.063, +0.591]<br />
VIF 2.64; P 0.112</td>
</tr>
<tr class="even">
<td>Calendar × isolation → feeding redundancy − distinctiveness</td>
<td>−0.413 [−0.680, −0.147]<br />
VIF 2.20; P 0.003</td>
<td>−0.399 [−0.620, −0.178]<br />
VIF 1.33; P 0.00063</td>
<td>−0.315 [−0.501, −0.128]<br />
VIF 1.22; P 0.001</td>
</tr>
<tr class="odd">
<td>Wet3 → NND SES</td>
<td>−0.175 [−0.532, +0.181]<br />
VIF 8.25; P 0.330</td>
<td>−0.056 [−0.351, +0.239]<br />
VIF 5.14; P 0.705</td>
<td>−0.065 [−0.326, +0.197]<br />
VIF 3.53; P 0.623</td>
</tr>
<tr class="even">
<td>Wet3 → all-shape FDis</td>
<td>−0.212 [−0.687, +0.263]<br />
VIF 8.25; P 0.375</td>
<td>−0.129 [−0.463, +0.204]<br />
VIF 5.14; P 0.441</td>
<td>−0.143 [−0.467, +0.180]<br />
VIF 3.53; P 0.379</td>
</tr>
<tr class="odd">
<td>Continuity → locomotion FDis</td>
<td>+0.047 [−0.331, +0.425]<br />
VIF 9.74; P 0.804</td>
<td>+0.033 [−0.174, +0.241]<br />
VIF 3.89; P 0.749</td>
<td>−0.003 [−0.208, +0.202]<br />
VIF 2.15; P 0.977</td>
</tr>
<tr class="even">
<td>Continuity → locomotion − feeding</td>
<td>+0.315 [−0.129, +0.760]<br />
VIF 9.74; P 0.161</td>
<td>+0.194 [−0.118, +0.505]<br />
VIF 3.89; P 0.219</td>
<td>+0.085 [−0.206, +0.375]<br />
VIF 2.15; P 0.561</td>
</tr>
</tbody>
</table>

Intervals and displayed P values are nominal. Within each panel and specification, adjusted values for the six tests are in reduced_effects.csv. Wet3 retains its negative direction under both reductions in all three exposure sets; continuity–locomotion does not. The reduced conditioning sets address predictor overlap but estimate different conditional associations, not a test of the original model's validity.

**Table S18. Two-timing model: dry6 and calendar × isolation on fixed supports**

<table>
<colgroup>
<col style="width: 32%" />
<col style="width: 33%" />
<col style="width: 33%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Exposure</strong></th>
<th><strong>Richness − locomotion</strong></th>
<th><strong>Feeding redundancy − distinctiveness</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td>Original 361</td>
<td>+0.227 [+0.059, +0.396]<br />
P(adj)=0.018</td>
<td>−0.167 [−0.298, −0.037]<br />
P(adj)=0.018</td>
</tr>
<tr class="even">
<td>Original, matched 260</td>
<td>+0.279 [+0.074, +0.485]<br />
P(adj)=0.009</td>
<td>−0.242 [−0.402, −0.082]<br />
P(adj)=0.007</td>
</tr>
<tr class="odd">
<td>240 earlier, n=260</td>
<td>+0.212 [+0.033, +0.392]<br />
P(adj)=0.043</td>
<td>−0.266 [−0.550, +0.018]<br />
P(adj)=0.066</td>
</tr>
<tr class="even">
<td>240 recent, n=260</td>
<td>+0.373 [+0.014, +0.733]<br />
P(adj)=0.042</td>
<td>−0.390 [−0.612, −0.168]<br />
P(adj)=0.002</td>
</tr>
<tr class="odd">
<td>24 draws, 2019-21</td>
<td>+0.006 [−0.208, +0.220]<br />
P(adj)=0.955</td>
<td>−0.180 [−0.420, +0.060]<br />
P(adj)=0.275</td>
</tr>
<tr class="even">
<td>96 draws, 2019-21</td>
<td>+0.133 [−0.072, +0.338]<br />
P(adj)=0.198</td>
<td>−0.271 [−0.546, +0.004]<br />
P(adj)=0.106</td>
</tr>
<tr class="odd">
<td>240 draws, 2019-21</td>
<td>+0.170 [−0.027, +0.367]<br />
P(adj)=0.095</td>
<td>−0.291 [−0.580, −0.003]<br />
P(adj)=0.095</td>
</tr>
<tr class="even">
<td>24 draws, 2022-24</td>
<td>+0.082 [−0.153, +0.317]<br />
P(adj)=0.484</td>
<td>−0.259 [−0.496, −0.022]<br />
P(adj)=0.066</td>
</tr>
<tr class="odd">
<td>96 draws, 2022-24</td>
<td>+0.298 [−0.085, +0.681]<br />
P(adj)=0.124</td>
<td>−0.381 [−0.629, −0.133]<br />
P(adj)=0.006</td>
</tr>
<tr class="even">
<td>240 draws, 2022-24</td>
<td>+0.414 [+0.012, +0.816]<br />
P(adj)=0.044</td>
<td>−0.431 [−0.670, −0.192]<br />
P(adj)=0.001</td>
</tr>
</tbody>
</table>

The two principal contrasts preserve their direction across all shown exposures. The dry6 contrast is supported in both periods on the matched 260 basins under two-contrast adjustment; the historical feeding interaction interval includes zero, whereas the recent comparison is supported under both matching schemes at 240 draws. On the identical 224 basins at earlier 240, neither contrast passes the two-test adjustment (both adjusted P=.095). These are post hoc sensitivities, not independent biological replications or confirmatory tests.

## Supplementary tables and machine-readable source outputs

| **Table** | **Content**                                                                           | **Frozen artifact**                                                                              |
|-----------|---------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------|
| S1        | Frame and geographical support                                                        | frames.csv; 18321674190                                                                          |
| S2        | All nested fits, including adjusted R²                                                | fits.csv; 18321674190                                                                            |
| S3        | All conditional coefficients, CIs, nominal and adjusted p                             | effects.csv; 18321674190                                                                         |
| S4        | All paired transfer comparisons (including realms and block CV)                       | transfer.csv; 18321674190                                                                        |
| S5        | With/without-coverage coefficient sensitivity                                         | coverage_effects.csv; 18324071082                                                                |
| S6        | With/without-coverage transfer sensitivity                                            | coverage_transfer.csv; 18324071082                                                               |
| S7        | Contextual moderation estimates                                                       | effects.csv; 18321872542                                                                         |
| S8        | Contextual moderation slopes                                                          | slopes.csv; 18321872542                                                                          |
| S9        | Contextual moderation geographic transfer                                             | transfer.csv; 18321872542                                                                        |
| S10       | Draw support, basin descriptors; acquisition ledger                                   | support_counts.csv; basin_descriptor_support.csv; source_ledger.csv; artifact 18446366734        |
| S11–S13   | All remeasured coefficients including available and paired support, 24-draw summaries | focal_effects.csv; effects.csv; fresh24_effect_spread.csv; artifact 18446366734                  |
| S14       | Direct paired coefficient differences                                                 | paired_coefficient_differences.csv; artifact 18452259563                                         |
| S15       | Disjoint-draw precision, cross-era descriptor agreement                               | sampling_repeatability.csv; artifact 18452259563; descriptor_agreement.csv; artifact 18446366734 |
| S16–S18   | Full VIF, correlations, reduced coefficients and classical/cluster SE                 | Suiiki_VIF_audit_v0.9.zip; vif.csv; water_correlations.csv; reduced_effects.csv; vif_audit.py    |

Original analysis panels, predictions, frozen figures and Tables S1–S9 remain in their existing source artifacts. The complete remeasurement and paired precision outputs are available at https://github.com/zuizui0223/suiiki/actions/runs/53226471345 and https://github.com/zuizui0223/suiiki/actions/runs/53267949399 respectively. The source-code branch and complete historical and recent acquisition receipts are identified in the manuscript. These packages are reproducibility checkpoints with finite retention, not permanent public data deposits. Original input redistribution terms and author metadata remain to be confirmed before journal submission.
