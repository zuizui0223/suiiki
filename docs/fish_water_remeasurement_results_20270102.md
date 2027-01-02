# Completed water remeasurement — 2027-01-02

Frozen v0.8 remains unchanged. [Run 53226471345](https://github.com/zuizui0223/suiiki/actions/runs/53226471345) completed all 24 acquisition shards and reduction; verified artifact 18446366734. All 91 tiles and 6,552 tile-month files returned; all 95,304 planned draw IDs were selected (86,640 fresh). Of 6,861,888 planned point-month states, 5,659,599 are observed dry/wet: 2,693,184 / 3,430,944 (78.50%) in 2019–21 and 2,966,415 / 3,430,944 (86.46%) in 2022–24. Unobserved states remain unknown. Median distinct pixels per basin at 240 draws: 240 (range 136–240); no extra basins or fish data selected. Historical VER5-0 and modern v1.5 are different processing editions: not a clean temporal-change design. All fits use the same frozen basin assemblages.

## Comparison using 240 fresh draws

330 modern and 272 historical basins pass unchanged descriptor-support rules, with a 260-basin paired intersection (59 geographical blocks). 31 modern and 89 historical basins fail these rules; historical calendar coverage is a major reason. All six focal directions agree in both 240-draw periods with the old exposure fitted to these exact same 260 basins, as well as with the original full 361-basin estimates. Magnitudes and confidence intervals are not all unchanged.

| focal effect | archived, same 260 | 2019–21 fresh240 (95% CI) | 2022–24 fresh240 (95% CI) |
|---|---:|---:|---:|
| wet3 → NND SES | -0.165 | -0.401 [-0.815, 0.013] | -0.175 [-0.532, 0.181] |
| wet3 → all FDis | -0.233 | -0.388 [-0.796, 0.020] | -0.212 [-0.687, 0.263] |
| continuity → locomotion FDis | +0.181 | +0.154 [-0.196, 0.503] | +0.047 [-0.331, 0.425] |
| continuity → locomotion minus feeding | +0.308 | +0.073 [-0.300, 0.446] | +0.315 [-0.129, 0.760] |
| dry6 → richness minus locomotion | +0.290 | +0.216 [0.031, 0.402] | +0.398 [-0.047, 0.844] |
| calendar × graph isolation → red minus unique | -0.281 | -0.234 [-0.526, 0.057] | -0.413 [-0.680, -0.147] |

Original-standardized coefficients and cluster-robust nominal 95% intervals. The contemporary isolation interaction remains Holm-adjusted significant (p=0.0355 paired, p=0.0004 on available 330). On available basins wet3 → NND SES in modern period is -0.285 [-0.545,-0.025] (nominal p=0.0322, Holm p=0.289); historical wet3 → all FDis is -0.407 [-0.806,-0.007] (nominal p=0.0462, Holm p=0.416), dry6 richness-minus-locomotion +0.205 [0.017,0.393] (nominal p=0.0332, Holm p=0.299). Report the full results, not only these selected comparisons. This is convergent directional evidence rather than full restoration of original significance.

## 24 → 96 → 240

All 6 signs match across both eras at 96 (first group) and 240 on the identical 224 common basins (54 blocks). All 6 also match in the second 96-draw group for both eras on its 260 matched basins; first 96 group on its own 251 matched basins has a small negative old-era locomotion-minus-feeding estimate (-0.035), as opposed to +0.029 on the 224 common basins. Ten disjoint 24-draw groups: old-era wet3-NND/all-FDis directions 10/10 each; modern 9/10 each; dry6 contrast 9/10 old and 10/10 modern; isolation interaction 10/10 each; continuity-locomotion 9/10 old, 6/10 modern; continuity locomotion-minus-feeding 8/10 each. These repeated draws share the same faunas and are not independent datasets.

Disjoint-draw repeatability: compare first vs second 24 group and first vs second 96 group on exactly the same supported basin sets. RMSE between groups (not error against a true census):

| period/comparable basins | wet3 | dry6 | continuity | calendar |
|---|---:|---:|---:|---:|
| 2019–21 / 230 | .0498→.0238 | .0670→.0343 | .1285→.0632 | .0215→.0117 |
| 2022–24 / 287 | .0513→.0245 | .0641→.0296 | .1300→.0583 | .0250→.0117 |

45.7–55.2% less between-draw divergence; all-10-group pairwise sensitivity (169 and 218 basins, respectively) similarly yields 47.4–55.0% reductions. Same 240 draws across both periods (260 basins): Spearman mean fraction .945, wet3 excess .784, dry6 excess .710, continuity .869 and calendar excess .755.

## Direct coefficient-change audit (post-remeasurement)

`scripts/fish_water_paired_precision.py` uses the identical block sets and joint cluster influence scores to compare coefficients rather than infer difference from separate CIs. All marginal coefficients and CI endpoints are checked against completed artifacts to <1e-8. The six 240-draw comparisons against the archived model or across periods (260/59 blocks) have intervals containing zero for each change; no evidence of a directional shift, not evidence of equivalence. The 96→240 comparisons on common 224 have intervals containing zero for all six changes in both eras. First-24→first-96 in 2019–21 has more negative wet3 coefficients for NND (-.268→-.605, change -.337 [-.590,-.084]) and all FDis (-.219→-.552, change -.334 [-.578,-.090]); Holm across six paired tests ≈.050 and .050. These are post hoc contrast diagnostics from a particular fixed draw sequence, not independent confirmatory tests. Re-run using the new paired-precision workflow without additional source downloads.

## Manuscript implications

The density experiment establishes sampling repeatability more clearly than a new general ecological mechanism; the central association of excess wet spells with morphological packing and overall dispersion is directionally supported across new draws and nonoverlapping windows, and dry6 relative richness/locomotion and seasonal-isolation contrasts also show robust directional agreement. Continuity/locomotion coefficients are attenuated and uncertain in the larger-draw paired analysis; do not claim equal magnitudes or universal responses. Keep v0.8 and report remeasurement as a separate validation section after author review, including incomplete historical coverage and sensor/edition distinction. No eDNA entered the manuscript.
