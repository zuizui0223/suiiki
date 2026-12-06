# Recession biological endpoint: no further chronology fitting

## External data availability closure

Run 47655060999 and acquisition 47655060948 failed HTTP 502 at Fish_pumping.csv despite bounded retries; no restricted-area result. Cube run 47655253623: pinned v4, exact three-file SHA-256 manifest; API 401, official dataset landing page 200 but no matching advertised public file link. No Cube data acquired. Stop automatic retries for these branches. Preserve previous verified Rio Grande CPUE/recapture results. No new biological conclusion from failed acquisitions.

## Rio Grande cross-source conditional area requirement

Use already archived published red-shiner site-by-visit catch table and raw-derived site/visit seined-area and wet-point receipts. Aggregate count sums, arithmetic mean site CPUE and numbers increasing must match the earlier raw-data summary before using a visit. Visits 3 and 5 pass exactly (site identity relies on published table numbering and archived crosswalk, not direct raw count parity); visit 4 fails and is not used. At visit 3, wet points changed by -15.3% to +10.5%, while CPUE rose at every site. Conditional constant local abundance and constant catchability imply required area ratio A_t/A_0 = CPUE_0/CPUE_t. Under original paper's product area representation (mean transect width × reach length × wet point fraction), the corresponding required mean width ratio equals required area ratio divided by wet point ratio. These are **required**, not observed, area/width ratios. At final site 9, all habitat points dry despite sampled fish, width requirement is undefined. No imputation, no causal claim, no inference of actual width, true retention, migration or abundance. This is a transparent bridge between EOG constraint logic and actual sampling observations, not a substitute for area analysis.

## New macroscopic response with existing fish and hydrograph artifacts

Do not revisit the completed national chronology tests, flow feature thresholds or exposure-window tuning. A separate ecological estimand is warranted by the managed-recession CPUE finding: are low-flow periods associated with higher aggregate observed CPUE at individual monitored reaches, and does taxonomic effective richness or evenness change simultaneously? Use only the existing hash-checked complete-gap cohort (378 intervals, 118 reaches, 335–395 days), verified archived fish CPUE matrix and four gap-stage artifacts from run 47307510068. This is an independent geographic system from Rio Grande, but an already opened national panel, not a preregistered independent replication of the chronology study. No new external data requests.

Primary response log(total electrofishing CPUE at second survey / first survey). Secondary responses log ratios of richness, inverse-Simpson effective taxa and effective taxa/richness. This contrasts total sampled catch per effort and community dominance, not spatial concentration between reaches. Exposure fixed to the fraction of strictly intervening days at or below the first preceding-year Q20 threshold, with 0.10 increments; not an observed drought/dry-bed threshold. Primary model within-reach demeaning, cluster-robust covariance by reach, same fixed baseline/effort/fished-length/season/year/lag/initial low-flow controls for all outcomes, no arbitrary imputation of missing sampled length. Omit reaches without repeated informative exposure. Report realized support, effect estimates, unadjusted exploratory CIs and negative outcomes. Two fixed sensitivities: omit baseline outcome controls, retain only existing length-comparable cases. No refitting earlier outcomes, no threshold search, no outcome-dependent site exclusion. CPUE may change due to catchability, local demographic change or movement, and no inundation geometry exists for this panel. Results cannot establish local retention or concentration per square metre. Independent datasets with measured water extent and fish sampling remain necessary.


## Completed macro diagnostic (run 47656210198)

Workflow succeeded; all four gap-stage hashes and the fish matrix hash matched. 378 complete-gap cases / 118 reaches retained. Within-reach primary models used 327 intervals / 67 informative reaches; length-comparable sensitivity used 325 / 67. Per 10 percentage points more intervening days at/below the frozen initial Q20 reference:

| Outcome | Primary percent change (exploratory 95% CI) | No baseline outcome controls | Length comparable |
|---|---:|---:|---:|
| Total CPUE ratio | +1.55 (-3.43, +6.79) | +4.32 | +0.97 |
| Richness ratio | -0.26 (-1.53, +1.03) | +0.67 | -0.34 |
| Inverse-Simpson effective taxa ratio | -0.61 (-2.27, +1.08) | -0.50 | -0.80 |
| Effective taxa / richness ratio | -0.35 (-2.25, +1.59) | -1.16 | -0.45 |

All 12 intervals include zero. Total CPUE, effective taxa and evenness retain point-estimate direction across specifications, but no resolved general effect. Richness direction changes. No confirmation of the Rio Grande acute-recession local CPUE increase at annual survey spacing and with a relative low-flow exposure proxy. This does not establish equivalence or contradict short-term local concentration, because actual wetted area, habitat-specific catchability and immediate timing were not measured. Do not tune further thresholds, windows or subgroups on this panel. Archive full receipt in evidence/federal_low_flow_concentration_20261206.json. Next ecological validation requires actual repeated wet-area measures with paired fish sampling, rather than more model variants on the same records.
