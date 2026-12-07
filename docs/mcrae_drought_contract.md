# McRae Creek independent experimental recession test

The Rio Grande and Cube source failures remain frozen; no further automatic retries. The complete-gap USGS analysis is closed: all 12 exploratory CIs include zero. Do not tune prior exposure definitions.

## Source

Maffia, M.; Swartz, A.; Warren, D.; Segura, C. (2024). Drought experiment on aquatic vertebrate populations in McRae Creek, HJ Andrews Experimental Forest, 2022. EDI package knb-lter-and.12112.3, DOI [10.6073/pasta/75ff37f814062249c02f27173e0efdce](https://doi.org/10.6073/pasta/75ff37f814062249c02f27173e0efdce). Official metadata [AS014](https://andrewsforest.oregonstate.edu/data/datacatalog/AS014), published 2024-10-08. CC BY 4.0. Data were provided by the HJ Andrews Experimental Forest research program, funded by the NSF LTER program (DEB 2025755), US Forest Service Pacific Northwest Research Station, and Oregon State University.

Exact public catalog metadata: vertebrate 268 rows, cross-section 62, pool 31, temperature 44,731. Match entity bytes and published MD5, validate EML codebook and CSV identities before any fit. Source license and credits preserved. Raw tables are not committed.

## Design fixed before data inspection

One upstream reference reach R (45 m), middle low-flow Q (50 m), downstream warmed T (45 m). Before July and after September 2022, 51-day manipulation. One reach per treatment; reach position and intervention cannot be statistically separated, and no independent treatment replication. Coastal cutthroat trout CT and giant salamander DC are separate taxa; do not count DC as a fish.

Primary descriptive contrast: within each reach, compare first-pass counts and their area-normalized ratios (common cross-section positions; mean wetted width times reach length). Pair the same position grid before/after, report excluded unmatched positions. Endpoint-extended trapezoid width integration sensitivity. Report counts and area independently, not infer survival from their ratio. Compare log/ratio changes of Q and T to R descriptively. Secondary same-first-two-pass total and fixed two-pass closed homogeneous-catchability profile N; no finite estimate if catches do not decrease. The third pass in July is not included in the primary comparison because September had only two passes. Do not assign abundance zero to unobserved periods; no pseudoreplicated p-values.

Evaluate whether high local catch density is accompanied by lower, unchanged or increased first-pass count and model-based N, not treat CPUE as known true abundance. Compare the observed count ratio to unity and observed density ratio to the inverse area ratio implied by fixed local N. Pool measurements are descriptive habitat structure, not true volume or known persistent individual pools. Record VIE tag origin/destination and PIT matches separately, no probability of survival or movement without observation model. Temperature check uses complete 96-observation logger-days in 2022-07-23 through 2022-09-07. No treatment inference from many logger days. If raw metadata/fields disagree with these assumptions, stop or report unavailable endpoints rather than force agreement. One independent experiment relative to Rio Grande, not evidence of universal effects or a pure time-scale difference.

## Source access recovery

Run 47730037313 passed the self-tests but the EDI public metadata URL returned HTTP 403. No raw records were acquired or biological results computed. The independently hosted original Andrews Forest catalog explicitly lists four DATA links with the pinned file sizes and MD5s. Make one bounded recovery attempt by reading its two official landing pages and following only their advertised public entity URLs; require byte-identical files and exact row counts before analysis. No retry of the denied EDI host, no guessed download endpoint, and no authentication bypass. If this path fails, keep the acquisition blocked. Because published EML metadata has already been checked against the catalog, the alternate path validates pinned bytes and table schema in the analysis rather than requiring the denied EML file.

Run 47730185461 completed with failure: two official catalogs accessible, data links returned nonmatching HTML rather than any of the four frozen files. See evidence/mcrae_access_closure_20261207.json. Close acquisition pending legitimate access to the data; no ecological estimate.
