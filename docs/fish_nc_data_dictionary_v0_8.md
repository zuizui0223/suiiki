# Minimum model-input data dictionary

Data are the exact frozen basin summaries (not new estimates) from the 361-basin analytical frame. One row per basin; route eligibility is derived by the original complete-case criteria. Missing route fields are not imputed. Geographic blocks and reference membership retain the original model definitions.

| Column | Definition |
|---|---|
| basin | Original drainage-basin identifier; join key for source geometry and climate reconstruction |
| region | Freshwater biogeographic realm; categorical fixed effect |
| block | Original geographic-block identifier used for clustered inference and transfer |
| basin_lon, basin_lat | Basin centroid longitude and latitude in decimal degrees |
| log_area | Natural logarithm of basin area in km² |
| abs_lat | Absolute centroid latitude |
| log_river_density | Original transformed river-length density covariate |
| stable_snap_coverage, dynamic_snap_coverage | Area coverage for higher-occurrence and less persistent water snapped to river graph |
| coverage | Fraction of native fish species matched to the complete nine-trait panel |
| observed_fraction | Fraction of valid observations in monthly history |
| within_pixel_variance | Within-location temporal variation in wet-state observations |
| variable_draw_share | Share of fixed water-location draws with variable observed states |
| dry6_null, wet3_null | Expected fractions of six-month dry and three-month wet windows conditional on annual wet counts and observation masks |
| interannual_variance | Interannual variation in sampled wet fractions |
| mean_amount | Natural log of occurrence-weighted water area / basin area |
| mean_fraction | Recent monthly water fraction on sampled locations |
| recurrence, continuity | Lag-12 and lag-1 equality of observed monthly states |
| dry6_excess, wet3_excess | Observed minus null fractions for six-month dry and three-month wet spells |
| calendar_excess | Excess calendar-month state repetition relative to count-conditioned expectation |
| straight_far20, graph_far20 | Share of less persistent mapped water >20 km from higher-occurrence water, Euclidean and graph distances respectively |
| path_wet_fraction | Average observed wetted fraction of qualified shortest paths |
| distance | Original route-distance context variable |
| static_path_access | Static structural accessibility context |
| log_gate_routes | Original transformed qualified route count |
| gate_observed_share | Route synchronization observation coverage |
| dynamic_wet_rate | Observed endpoint wet fraction |
| expected_opportunity | Count-conditioned null expected route/reference co-availability |
| gate_excess | Observed minus expected synchronization of wet endpoint and route/reference availability |
| richness, native_richness | Natural logs of matched and native species counts respectively |
| all_fdis, locomotion_fdis, feeding_fdis | Mean distance to trait centroid, divided by square root of trait dimension, for the common nine-, four-, five-trait axes |
| all_ses, locomotion_ses, feeding_ses | Standardized effect size of corresponding FDis against equal-richness realm pools |
| local_nnd_ses | Standardized nearest-neighbour morphological distance relative to equal-richness realm pools |
| red_ses, unique_ses | Richness-conditioned SES of counts of feeding forms in lowest/highest quartiles of regional five-neighbour distinctiveness |
| log_native_species | Original separately recorded log native-species endpoint used in coverage sensitivity |

early_reference_membership.csv: basin and block of the 256 early basins. Later membership and geographic-disjoint eligibility are determined by these fields. The build checks that excluding early records outside the common frame changes no static or route disjoint memberships.

context_pool_packing.csv: basin and region-centred precomputed local pool-packing score (negative mean nearest-neighbour distance of 40-species draws from the early-neighbour species pool). The 359 records and ordering are retained. This is the moderator as entered into the frozen context-model code after upstream centering.

Climate columns deliberately absent: bio1 (annual mean temperature), bio4 (temperature seasonality), bio12 (annual precipitation), bio15 (precipitation seasonality), low_precip (= -log1p(bio12)); all are original WorldClim zonal means/transformation in original provider units. Regenerate those columns with the included script. The other model variables must not be silently substituted, rounded or re-standardized outside the original model code.

Refer to the v0.8 Methods and SI for exact window, null-model, route, spatial and trait constructions. The code determines response and predictor standardization from each analysis's reference partition, including interaction terms.
