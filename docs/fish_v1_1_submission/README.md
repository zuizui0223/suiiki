# Fish manuscript v1.1 — scientific submission candidate (2027-01-02)

**Habitat timing and network isolation reveal functional structure beyond freshwater fish richness**

Intended first target: Nature Communications. This scientific candidate substantially strengthens the ecological story of [v1.0](../fish_v1_0_submission/README.md) (93179bfc25302b225620ba95f511081a2f9bfe76) without new statistical fits, new biological datasets, or any independent eDNA results. This is an author-review candidate, not journal submission or author consent.

| Deliverable | Browser | Word | PDF |
|---|---|---|---|
| Main (five figures, 18 pages) | [Text](manuscript.md) | [DOCX](Suiiki_Manuscript_v1.1.docx) | [PDF](Suiiki_Manuscript_v1.1.pdf) |
| Supplementary Information (15 pages) | [Text and tables](supplementary_information.md) | [DOCX](Suiiki_Supplementary_Information_v1.1.docx) | [PDF](Suiiki_Supplementary_Information_v1.1.pdf) |
| Cover letter (draft) | — | [DOCX](Cover_letter_v1.1.docx) | [PDF](Cover_letter_v1.1.pdf) |

## Ecological narrative

At comparable water availability, three linked aspects of fish morphological structure become distinguishable: locomotion dispersion relative to richness, morphological spacing conditional on richness, and relative representation of similar and distinctive feeding forms as seasonal recurrence intersects with network isolation.

1. [Fig. 1](figures/Fig1.pdf): equal annual habitat availability, contrasting interruption length and network context, plus the frozen global map.
2. [Fig. 2](figures/Fig2.pdf): dry-spell richness–locomotion divergence and wet-spell clustering/trait packing in one figure.
3. [Fig. 3](figures/Fig3.pdf): feeding-class decomposition, conditional recurrence slope, direct interaction and component signs in both 240-draw periods.
4. [Fig. 4](figures/Fig4.pdf): all three directions on common 224-basin support at 24/96/240 draws and two periods.
5. [Fig. 5](figures/Fig5.pdf): original 361 and matched 260, full models versus reduced models; packing attenuates, two principal contrasts are most consistently supported.

## Evidence checks

- Original dry-spell direct contrast +0.287 [0.082, 0.493], Holm P=.055; two-timing contrast +0.227 [0.059, 0.396] in the 361 basins, +0.212 [0.033, 0.392] and +0.373 [0.014, 0.733] at 240 draws in matched earlier and recent 260-basin panels.
- Wet3 all-shape FDis −0.223, Holm P=.029; richness-matched NND −0.265, Holm P=.0017. Both retain negative signs at 96/240 draws in both periods; 10/10 earlier and 9/10 recent fresh 24-draw groups. Focal-only wet3 NND attenuates particularly recently (−0.056), not a comparably resolved independent effect.
- Original feeding similar-form interaction −0.136 [−0.220, −0.052], Holm P=.0240; distinctive-form interaction +0.116 [0.051, 0.180], Holm P=.0082; direct −0.251 [−0.362, −0.141], Holm P=.00030. Both component signs persist at 240 draws in both periods; earlier intervals overlap zero, recent distinctive-form adjusted P=.0287 and similar-form P=.3035. Recent full direct interaction Holm P=.0355.
- All seven pointwise positive geographic-disjoint comparisons from frozen synthesis are now recorded in prose or SI and exact source rows; four occur in the smaller 48-basin, route-qualified test for morphological endpoints. Not a claim of universal or independently replicated predictive improvement.
- Original four supplementary figures, all 17 SI table XML nodes, 37 citations in original first-citation order, and full result archives are retained. Abstract 147 words. Continuity is ancillary and predictor-sensitive. Raw fish observations were not repeated in the two water windows; the results are comparative associations, not direct experimental estimates of dam release or climate-change effects.
- All page renders and five figure exports reviewed. Source-data rows are exact filters from the frozen static, matched remeasurement and VIF results. Positive and negative results retained.

## Numeric evidence and reproducibility

- [Main figure source data](Source_Data_v1.1.zip) and [plotting code](plot_figures.py); extract ZIP beside code.
- [S1–S9 original frozen tables](Supplementary_Tables_S1-S9_frozen.zip) (byte-identical v0.8 archive).
- [S10–S15 coefficients and precision](Supplementary_Tables_S10-S15_coefficients.zip) and [support and acquisition ledger](Supplementary_Tables_S10-S15_support.zip): full existing aggregate outputs including all 47,628 remeasurement coefficient rows and paired comparisons.
- [S16–S18 reduced-model/VIF tables and code](Supplementary_Tables_S16-S18_reduced_models.zip).
- [Reference ledger](reference_ledger.json), [file hashes](SHA256SUMS). These are scientific result tables and aggregate diagnostics. Raw rasters, point-month states, restricted climate covariates and full model inputs are not redistributed. Original Actions receipts are retained in Methods/SI; durable result-table files are now directly available here.

## Before actual journal submission

Obtain author approval, verify author and affiliation information, contributions, funding, competing interests, and the actual persistent archive DOI / data and code licences. Complete the journal reporting form. Review input redistribution terms; no public data deposit, author declaration, preprint or journal submission is implied.
