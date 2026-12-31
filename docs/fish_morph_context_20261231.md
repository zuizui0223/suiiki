# Morphological diversity: contextual moderation (2026-12-31)

Run: https://github.com/zuizui0223/suiiki/actions/runs/52946463788 (success).
Code: 982f0a32e97a8c66bdbf862ef45aa25485e31836.
Artifact: fish-morph-context-results (18321872542): effects.csv, slopes.csv, transfer.csv, pool_context.csv, analysis_panel.csv.

## Fixed support and tests
359/361 common basins, 64 geographic blocks, 256 early, 103 late, 80 late outside early blocks (18 blocks). Two basins excluded by common-support/pool eligibility. Indo-Malay 144, Neotropic 110, Australasia 52, Afrotropic 39, Nearctic 14. Nine morphology axes; 4083 matched species in original support. Local potential pool: nearest 20 available early basins in same realm outside focal block, rarefied to 40 species, 99 samples; within-realm centered packing. Four moderators (low precipitation, precipitation seasonality, mean water amount, pool packing) x three previously selected endpoints; Holm across 12 per scope. The endpoints and later basins have already been examined in prior runs, so this is a geographic sensitivity analysis, not an independent prospective confirmation. SES outcomes still use the full regional reference pool defined earlier. Observational association, not actual movement or niche use.

## Results
No added interaction reached p<0.05 globally (all Holm p=1). At each of -1, 0, +1 early SD of each moderator, conditional focal estimates retained the original direction:
- Long wet spells vs local nearest-neighbor morphology SES: beta -0.329 to -0.215; 12/12 pointwise 95% CIs exclude zero.
- Long dry spells vs standardized richness minus locomotion FDis: +0.219 to +0.340; 10/12 pointwise intervals exclude zero.
- Calendar regularity x river-network isolation vs standardized feeding redundancy minus distinctiveness SES: -0.272 to -0.093; 8/12 pointwise intervals exclude zero.

These are model-based conditional estimates at fixed moderator values, not separate independent replications. No evidence that climate or local pool packing generally modifies the three associations. Feeding contrast x low precipitation: late beta -0.234 nominal p=.00474 Holm=.0569, late-disjoint beta -0.233 nominal p=.0121 Holm=.145; exploratory. Pool-packing moderation reverses from early (-.222) to late (+.225); late-disjoint +.233. Early-to-disjoint transfer: none of 12 added interactions has a block-bootstrap 95% gain interval entirely above zero; feeding pool-packing interaction worsens MSE (3.295 to 3.777; gain -0.482, CI -1.038 to -0.071). Leave-realm-out prediction: feeding calendar*isolation*precipitation seasonality improves MSE in Australasia, Neotropic and Nearctic at nominal pointwise intervals, not across all regions nor on disjoint blocks; Nearctic has 4 blocks only. The holdout evaluation is retrospective; earlier full-panel SES construction and selection of outcomes limit independence. Model-based transfer gains are for additional moderator terms, not for the underlying temporal or isolation terms.

## Decision
Retain the main temporal-order and taxonomic-functional decoupling associations instead of adding universal climate/pool-dependent claims. Keep feeding calendar-isolation interaction as a secondary mechanism hypothesis. Next step: synthesize the distinct effects of annual amount, temporal schedule, static isolation and route timing in the same matched basins, with species richness and morphology on separate endpoints, and show effect sizes and uncertainty rather than continually searching for new moderator interactions.
