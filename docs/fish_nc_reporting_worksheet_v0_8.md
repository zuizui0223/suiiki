# Nature Communications | Reporting-summary completion worksheet (draft, not the official signed form)

Manuscript: Temporal habitat configuration reveals contrasting facets of freshwater fish diversity. The official reporting summary is available at https://www.nature.com/documents/nr-reporting-summary.pdf. Use the current form and verify all responses with the authors. The fields below are grounded in the frozen analysis and manuscript; no author declarations have been supplied.

## Statistical design and sample

- Research design: retrospective comparative macroecology using previously published native fish occurrences, morphological measurements, satellite water histories and network/environmental data. No original animal sampling, experimental manipulation or participant recruitment is reported.
- Unit: drainage basin. Static common complete-case frame of 361 distinct basins, 66 geographical blocks and six realms. Route subset 206 basins, 51 blocks. Repeated satellite observations contribute to basin metrics; the basin—not a pixel-month or individual fish—is the model row. Realm counts: Afrotropic 39, Australasia 52, Indo-Malay 144, Nearctic 14, Neotropic 110, Palearctic 2. The 4,083 trait-matched species are across the broader 541-basin frame, not the retained subset count.
- Sample-size rationale: available qualified archived basin records, after inventory, trait, water-observation and network support criteria. No prospective power calculation or experimental sample-size assignment is documented.
- Exclusion: native status, valid source identifiers, complete unconflicted nine-trait records; at least ten matched species and trait representation at least 20%; water-history and network coverage thresholds as described in Methods and SI. Missing satellite values not coded as dry. Candidate panel 541 basins; the common qualified static frame has 361. Route support is a subset. No post hoc outcome-dependent outlier exclusion is documented.
- Sampling of water: 24 fixed area-weighted draws within positive long-term occurrence support per basin, before reading the monthly states; 2022–2024 monthly record. Spell expectations preserve annual wet-month counts and masks. Long-term occurrence identifies higher-occurrence water, not field-verified refuges.
- Replication: geographic transfer uses retrospective early/later groups, 256/105 static basins; 82 later basins in 20 unseen geographic blocks. Model specifications reuse the same observations. Trait and regional reference pools were built before splitting, so this is not fully independent response construction. No independent eDNA results in the manuscript.
- Randomization and blinding: no randomized exposure assignment or experimental blinding (archived observational data). Sampling and richness-conditioned null draws are computational; distinguish these from experimental allocation. The focal results were selected retrospectively.
- Main statistics: OLS with realm fixed effects; block-clustered standard errors using t inference; standardized response and predictor terms. Pointwise 95% confidence intervals, nominal and Holm-adjusted probabilities. Holm families are model/endpoint/scope-specific; the coverage sensitivity uses its archived focal-term family. Separate response contrasts use differences of separately standardized responses. Regression models use the common complete-case panel.
- Prediction: ridge alpha 10, training-only feature and response scaling, geographic-block folds and disjoint transfer. Errors averaged within blocks then across blocks. 1,999 paired block bootstrap replicates, seed 404. Inferences are descriptive/predictive rather than causal; no within-basin turnover measured.
- Null comparisons: 299 equally rich regional draws for dispersion, 199 draws for nearest-neighbour distance; hypergeometric counts for redundant/distinctive forms. Annual sequence excess uses exact conditional expectations (ratio of expected counts), not a simulated flow process.
- Exact sample counts, model formulas, effect estimates, pointwise intervals, raw and adjusted probabilities: main text, SI, S1–S9 CSV files and per-panel source data.

## Software and data

- Frozen analysis workflow: run 52948705297, artifact 18321674190 (synthesis); run 52950437219, artifact 18324071082 (coverage sensitivity); run 52946463788, artifact 18321872542 (secondary context). Original early cohort: run 52878905405, artifact 18293827791. Reproducible code references in the manuscript.
- Original analytical environment: Python 3.11, NumPy 2.2.6, pandas 2.2.3, SciPy 1.15.3, statsmodels 0.14.4, scikit-learn 1.6.1; Matplotlib 3.10.3 and Basemap 2.0.0 for figures (archived workflow pins).
- Data sources: Tedesco et al. native inventories and basin polygons (Figshare), FISHMORPH v1.1 (RODARE), Global Surface Water v1.5 (JRC/Google), HydroATLAS/RiverATLAS v1.0, WorldClim 2.1. Version-specific references in manuscript. Figure-level and supplementary tables are packaged separately. A model-replay audit uses the archived analysis panel and early-cohort records without duplicating the full panel publicly. It does not independently validate upstream ingestion or ecological interpretation.
- Repository/deposition: durable archive and rights review remain pending. No unverified DOI, licence grant or public deposition is asserted. Check each underlying data source's conditions and make a documented, reproducible minimum dataset available to reviewers under the applicable conditions.
- Field work, experimental animals, biological sample collection, human subjects and human participants: no new collection or interventions reported. Authors must confirm applicability and required declarations. Ethics, funding, acknowledgements, competing interests, author list and approval: author confirmation required.

## Journal references for completion

- https://www.nature.com/ncomms/submit/how-to-submit
- https://www.nature.com/ncomms/editorial-policies/reporting-standards
- https://www.nature.com/documents/ncomms-submission-guide.pdf
- https://www.nature.com/documents/nr-reporting-summary.pdf
