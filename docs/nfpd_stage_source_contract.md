# England freshwater fish size-stage and observed flow source gate

Fountain Creek is frozen as insufficient support; do not change its gates. New source: Environment Agency National Fish Populations Database (NFPD), freshwater survey records from 1975 onward. The official documentation states national protocols became more consistent from 2001, includes zero-catch records, warns about historical length/width error and contrasts methods; individual, banded and bulk fish are distinct record types. It provides site/survey/species/run identifiers, effort, date, species, count, and measured length. Official sources:
- https://environment.data.gov.uk/ecology/explorer/downloads/
- https://environment.data.gov.uk/api/file/download?fileDataSetId=bc31487e-915d-4f53-9f92-59bce5935de4&fileName=Freshwater_fish_surveys_%28NFPD%29.pdf
- https://www.data.gov.uk/dataset/823e7de7-33a2-4fc6-9a79-4c7672130094/freshwater-fish-surveys-nfpd
- Open Government Licence; Environment Agency attribution.

Acquire the four nationwide archives in separate jobs (counts, measurement types, individual lengths, banded measurements); record acquisition time, response headers, observed SHA256, ZIP CRC, CSV header and row counts. No claim of publisher checksum for these rolling downloads. Retain verified archives temporarily with attribution; later check cross-table snapshot consistency, key uniqueness and count/measurement arithmetic. No ecological response values are collected in the inventory receipt.

Hydrology: CAMELS-GB v2, Coxon et al. (2025), doi:10.5285/9a46d428-958f-4ac1-86eb-94eee70c0955. Reference 671 catchments, daily series 1970-10-01 to 2022-09-30. Catalog sizes for topographic/hydrometry table and four shapefile components pinned to 2026-12-26 displayed directory. Acquire these only at this gate; daily series follow after mapping. Require documented same watercourse/reach association (catchment polygon membership is a candidate bound, not proof of exact-flow match; nearest straight-line alone is not accepted). Prefer open-licence CAMELS bulk data rather than redistribute NRFA raw API data, whose licence limits making data available for download.
https://catalogue.ceh.ac.uk/documents/9a46d428-958f-4ac1-86eb-94eee70c0955
Attribution: Contains data supplied by UK Centre for Ecology & Hydrology, British Geological Survey, Environment Agency, Natural Resources Wales and Scottish Environmental Protection Agency. Contains Natural Resources Wales information © Natural Resources Wales and database right. All rights reserved. © UK Centre for Ecology & Hydrology; © University of Bristol; Contains Environment Agency information © Environment Agency; derived from UK bedrock hydrogeological mapping and UK superficial productivity mapping, BGS © UKRI.

Next before fitting: restrict to post-2000 comparable nonselective freshwater surveys and same site/method/strategy/season and positive known effort. Distinguish size classes from actual ages; preregister species-specific boundaries from independent literature or usable age measurements, not observed fit. Reconcile measured and bin counts to total first-pass count; exclude ambiguous length, unmeasured bulk catch and contradictory sampling units rather than assume true zero. Count matched consecutive-year triplets, held sites and target years prior to fitting. Keep the existing minimum support of 40 triplets, 6 sites, 10 target years as a minimum floor; reserve independent spatial and forward-year evaluation. No causal demographic or local-flow claim prior to qualified mapping and outcome validation.

Alternative source: Green/Yampa smallmouth bass, doi:10.5061/dryad.76hdr7t5z, 2004–2022 matrices with 3 reaches, but age-0 catch only Middle Green and removal programs confound same-protocol natural dynamics; not primary.

## Verified acquisition, 2026-12-26

[Run 51923657608](https://github.com/zuizui0223/suiiki/actions/runs/51923657608) all five jobs succeeded. Counts: 373,946 rows. Measurement types: 657,372 rows. Individual: 7,595,350 rows. Banded: 198,485 rows. All four archives have same publisher Last-Modified 2026-12-14 10:28:41 GMT; hashes, CSV schemas and CRC verified locally. CAMELS two 671-row attributes and four shapefile components match catalog size. See archived source receipt. Stage support audit uses exact first pass survey/species/run IDs and total measured reconciliation, excludes multi-visit site-years rather than pick observations; counts only explicitly recorded zeros. Non-salmonid screening uses Latin binomial/genus rule, requiring later taxonomic review. Exact month, method, strategy and number-of-runs across years; equal length sensitivity. Survey is post-2000, England, completed, nonselective, length >1m and positive area; no method/strategy pooling. Nearest-gauge 0.5/1/2km is only a candidate screen (not a validated reach linkage); no flow assigned. No biological model is fitted until source and design qualify.

## First support run: measurement arithmetic gate blocked
[51923979219](https://github.com/zuizui0223/suiiki/actions/runs/51923979219) completed. 78,038 distinct surveys; 372,531 unique first-pass measurement keys; 6,038,836 individual and 147,932 band rows in first passes, zero orphan rows for each, 36 bad individual rows. 370,677 unique count/type joins; 310,430 first-pass count totals agree. Literal numeric-zero constraints gave 0 size-complete rows, not evidence of no measured fish. Archive this result unchanged. Diagnose null measurement-type totals explicitly: for individual/banded null only accept implied zero when corresponding measured counts are zero; blank bulk only when independently stored count and all length rows already reconcile exactly; reject positive bulk, invalid numeric totals, bad length and key conflicts. This inference is arithmetic, not an imputation or a biological result. Log strict and implied matches. Also explicitly restrict to electric fishing plus standard single-catch/depletion strategy (exclude named part-width or effort-only strategies), retain all-protocol coverage counts. No species-level effects or hydrological fits.

## Completed corrected support audit
[51924180867](https://github.com/zuizui0223/suiiki/actions/runs/51924180867) succeeded. Independently reconciled first-pass totals plus measured records imply no unmeasured fish for 259,489 rows; nine further rows fail measurement quality, yielding 259,480 complete. 94,653 eligible non-salmonid species-survey rows (88,426 positive, 6,227 explicitly zero), 43 binomial labels, 12 meet the minimum triplet floor. Direct age-label completeness (8,896 rows including zero records) does not meet the triplet floor for any species. Age labels are not all independently validated ages. Size-class definitions must be fixed separately from published data before outcomes; Anguilla, lampreys, migratory or taxonomically complex taxa need biological review rather than automatically pooling. Top support:

| Source species label | Triplets | Sites | Years | Same length | Within 2km same nearest gauge (candidate only) |
|---|---:|---:|---:|---:|---:|
| Leuciscus cephalus | 296 | 166 | 19 | 193 | 54 |
| Rutilus rutilus | 288 | 156 | 19 | 202 | 61 |
| Leuciscus leuciscus | 267 | 145 | 18 | 171 | 44 |
| Gobio gobio | 258 | 143 | 19 | 163 | 50 |
| Perca fluviatilis | 255 | 137 | 19 | 177 | 47 |
| Esox lucius | 254 | 131 | 17 | 174 | 62 |
| Anguilla anguilla | 200 | 119 | 19 | 125 | 43 |
| Cottus gobio | 160 | 91 | 17 | 105 | 21 |
| Barbatula barbatula | 98 | 65 | 14 | 70 | 21 |
| Phoxinus phoxinus | 66 | 41 | 13 | 50 | 20 |
| Barbus barbus | 53 | 33 | 15 | 39 | 15 |
| Alburnus alburnus | 46 | 32 | 15 | 26 | 8 |

The candidate distance is a screening bound on this fixed nearest-gauge rule, not a valid local-flow exposure. Complete station dates and hydrological reach identity are not yet tested. Next: qualify size thresholds using independent species-level and seasonal age-length literature, acquire official river network/waterbody geometry and map exact compatible reaches before retrieving daily flow. Retain an unconditional size-carryover panel even if flow support is limited, with held-site/forward-year comparisons and explicit zero/missingness treatment. No biological effect yet.
