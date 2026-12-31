# Integrated water amount, temporal organization, isolation and route timing (2026-12-31)

- Run: https://github.com/zuizui0223/suiiki/actions/runs/52948705297 (success)
- Analysis commit: a0f463232ccbde4adfd8287c1084eb4d0c6c24db
- Artifact 18321674190: fish-macro-synthesis-results (fits.csv, effects.csv, transfer.csv, frames.csv, predictions.csv, panel.csv).
- Static matched panel 361 basins / 66 blocks; early 256, later 105, 82 geographically disjoint (20 blocks); six realms, Palearctic only 2 basins. Route panel 206 basins / 51 blocks; early 141, later 65, disjoint 48 (12 blocks); five realms. Same complete cases within each panel, not across panels. 4083 fish species in original nine-shape common data.

## Nested model fit (in-sample R²)
| Endpoint | Static M1 amount | M2 time | M3 isolation | M3i interactions | Route M1 | M2 | M3 | M4a availability | M4b timing | M5 interactions |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Native species richness (fixed occurrence table) | .664 | .671 | .677 | .686 | .600 | .622 | .627 | .638 | .640 | .663 |
| Matched richness | .626 | .635 | .641 | .652 | .584 | .610 | .615 | .626 | .628 | .653 |
| All shape FDis | .240 | .256 | .271 | .302 | .263 | .293 | .309 | .341 | .345 | .367 |
| Locomotion FDis | .255 | .285 | .304 | .331 | .288 | .332 | .347 | .382 | .384 | .403 |
| Feeding FDis | .210 | .223 | .238 | .258 | .250 | .297 | .317 | .352 | .356 | .378 |
| Local NND SES | .131 | .157 | .161 | .173 | .184 | .216 | .218 | .223 | .235 | .276 |

R² increases by construction with nested regressors, not independent evidence. Baseline includes long-run and recent mean water amount plus climate/area/river density, annual marginal null expectations, interannual variance and observation/trait coverage. M3 adds straight-line and graph isolation together. M4a includes route coverage, distance, average wetness and expected opportunity. Gate excess is synchronization beyond year-specific expected opportunity, not realized fish passage.

## Conditional effects
Static M3: wet3_excess vs all FDis beta -.223 (95% CI -.369, -.078; Holm .0287); vs NND SES -.265 (-.399,-.131; Holm .00171). Lag-1 continuity vs locomotion FDis +.318 (.145,.491; Holm .00447); this differs from the excess probability of 3 wet months conditional on annual wet totals (wet3_excess). In M3i the latter is negative for locomotion FDis (-.228, Holm .0311) while continuity remains positive (+.338, Holm .0028). Calendar excess x graph isolation vs feeding red-minus-unique SES difference -.251 (-.362,-.141; Holm .000300). Dry6_excess vs richness-minus-locomotion +.287 (CI .082,.493; nominal .00684, Holm .0548 under expanded family). Route M4b wet3 excess vs native richness -.258 (CI -.423,-.092; Holm .0297). All eight primary gate excess coefficients have Holm p>=.808. Primary inference: temporal metrics are noninterchangeable and differ among taxonomic and morphological endpoints; mechanism is not established.

## Geographic transfer (paired block-level MSE; fixed ridge alpha 10, training scaling)
- Static early 256 -> geographically disjoint 82: M3 vs M1 native richness MSE .9011 -> .7944, +11.85% improvement, gain .1068 (pointwise block bootstrap CI .0063,.2181). Matched richness +10.4%, CI overlaps 0. M3 vs M2 native richness +7.22% (gain CI .0227,.1092); matched richness +6.51% (CI .0216,.1035). 
- Route early 141 -> disjoint 48: M2 vs M1 feeding FDis +3.33% (gain CI .0060,.1010); M3 vs M2 all FDis +6.52% (CI .0022,.1238). M3 vs M1 all FDis +10.0%, CI overlaps 0. M4a and M5 vs M1 all FDis +13.5%/+13.7%, both CI overlap 0. M5 vs M1 richness -12.2%; M4b vs M4a block CV worsens native richness by 5.1% (CI on gain -.056,-.009). No consistent improvement from route timing or all interactions on all regions.
- Static leave-realm-out positive pointwise gain intervals: M2 vs M1 Afrotropic all FDis +10.2%, richness-minus-locomotion +10.0%; Australasia native richness +8.5%; Indo-Malay NND SES +6.5%. M3 vs M1 Indo-Malay NND SES +7.7% and Afrotropic richness-minus-locomotion +12.1%. Route M4b vs M1 Australasia native richness +16.4%; M2 vs M1 Indo-Malay feeding FDis +16.3%. These are regional sensitivities, not universal transfer; compare additional M4b against M4a before attribution to dynamic timing. No region-general positive block-CV improvement for main endpoints.

## Boundaries and decision
Retain quantity + temporal configuration + static isolation as main ecological analysis, and use dynamic route synchronization as a secondary result. Do not conflate same-month/year recurrence, lag-1 continuity, and above-null consecutive inundation. Prediction is retrospective (prior examined cohorts, global FISHMORPH scaling and full regional null pools); SES outcomes are not independently constructed in held-out regions. Native table richness coverage is derived from matched/total species; treat coverage-adjusted native associations as conditional and test without coverage in manuscript sensitivity. Pointwise bootstrap intervals not multiplicity-adjusted; Holm for effects within endpoint/frame/model/scope, not across all exploration. No causal effect or actual movement inferred.
