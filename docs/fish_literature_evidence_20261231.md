# Literature evidence and manuscript positioning — 2026-12-31

Scope: targeted, DOI-verified comparison for the frozen fish macroecology analysis. This is not a systematic review or evidence that no equivalent study exists.

| Source | Established finding or contribution | How the present manuscript differs |
|---|---|---|
| Poff et al. 1997, [DOI](https://doi.org/10.2307/1313099); Lytle & Poff 2004, [DOI](https://doi.org/10.1016/j.tree.2003.10.002) | Natural flow regimes involve magnitude, frequency, duration, timing and rate of change, to which organisms can adapt. | Surface-water state sequence and its spatial context, not a new assertion that flow regimes matter. |
| Tonkin et al. 2017, [DOI](https://doi.org/10.1002/ecy.1761) | Seasonality and predictability are distinct dimensions with ecological consequences; global rainfall and stream-invertebrate turnover evidence. | Fish morphological dispersion and basin richness, using remotely observed monthly water rather than rainfall. The conditional null holds observed wet-month counts within pixel-years. |
| Mims & Olden 2012, [DOI](https://doi.org/10.1890/11-0370.1) | Hydrological regime associations with fish life-history strategies across 109 perennial US sites; 11 of 18 tested relations significant. | Global basin inventories and shape traits; sequence excess and mapped network isolation evaluated alongside habitat amount. |
| Messager et al. 2021, [DOI](https://doi.org/10.1038/s41586-021-03565-5) | Estimated 51–60% of global river length ceases flowing at least one day per year. | Satellite wet-state configuration is not interchangeable with streamflow cessation; the analysis links observed water configuration with fish diversity. |
| Carvajal-Quintero et al. 2019, [DOI](https://doi.org/10.1073/pnas.1902484116) | Drainage-network position and historical interbasin connectivity explain freshwater fish range size across 8,147 species. | Contemporary within-basin isolation from high-occurrence water, paired with temporal organization and assemblage-level endpoints. |
| Grill et al. 2019, [DOI](https://doi.org/10.1038/s41586-019-1111-9) | Global assessment of free-flowing rivers and fragmentation. | River-network distance to stable water is a different quantity; it does not account for every barrier, directionality or dispersal ability. |
| Gonçalves-Silva et al. 2022, [DOI](https://doi.org/10.3389/fenvs.2022.903974) | Four sites of an intermittent Brazilian river across three hydrological phases; functional dispersion higher during wet connected conditions, specialization/originality higher in dry pools. | Basin-scale morphological composition, not repeated local sampling of hydrological phases. Distinguishes locomotion and feeding traits. |
| Kelly & Bruckerhoff 2024, [DOI](https://doi.org/10.1111/fwb.14351) | Empirical fish community responses to cycles of wetting and drying. | No matched monthly assemblage data: present work tests spatial richness and trait associations, not recovery trajectories. |
| Toussaint et al. 2016, [DOI](https://doi.org/10.1038/srep22125); Su et al. 2021, [DOI](https://doi.org/10.1126/science.abd3369) | Global patterns of fish functional diversity, vulnerability and human-associated biodiversity change. | Links multiple morphological endpoints to count-conditioned water sequence metrics and high-occurrence water isolation rather than providing another global diversity map alone. |
| Zhang et al. 2026, [DOI](https://doi.org/10.1038/s41559-026-03106-1) | Global river eDNA synthesis: 1,818 sites in 113 rivers, multiple biodiversity facets and drainage characteristics. | Basin inventories, morphological dispersion and wet-state sequence null; eDNA could be an independent future validation, not part of these results. |

## Exact input sources

- Native fish occurrences / basins: Tedesco et al. 2017, [article](https://doi.org/10.1038/sdata.2017.141), [figshare collection](https://doi.org/10.6084/m9.figshare.c.3739145), polygon article 5245072.
- Morphology: Brosse et al. 2021, [article](https://doi.org/10.1111/geb.13395), [used FISHMORPH v1.1](https://doi.org/10.14278/rodare.1316).
- Water: Pekel et al. 2016, [article](https://doi.org/10.1038/nature20584); [JRC Global Surface Water downloads](https://global-surface-water.appspot.com/download), v1.5 monthly states 2022–2024 and long-term occurrence.
- Network: Linke et al. 2019, [article](https://doi.org/10.1038/s41597-019-0300-6), [RiverATLAS dataset](https://doi.org/10.6084/m9.figshare.9890531.v1).
- Climate: Fick & Hijmans 2017, [DOI](https://doi.org/10.1002/joc.5086).
- Functional dispersion: Laliberté & Legendre 2010, [DOI](https://doi.org/10.1890/08-2244.1).

## Positioning

Primary contribution: empirical separation of habitat amount from temporal configuration and network isolation, coupled to taxonomic and axis-specific morphological diversity within a common basin frame. The amount-preserving null is exact conditional on observed wet counts and observation masks, not a hydrological process model. The observed responses motivate ecological hypotheses about habitat filtering and refuge accessibility; not causal proof, individual movement, or niche dynamics. Route synchronization is a separate, less supported result. Geographic disjoint evaluation is retrospective; avoid calling it an independent prospective validation.

## Reproducibility checkpoints

- [Integrated analysis run](https://github.com/zuizui0223/suiiki/actions/runs/52948705297), artifact 18321674190.
- [Figure run](https://github.com/zuizui0223/suiiki/actions/runs/52950437219), artifact 18324071082 (five figures in PDF/PNG/SVG and sensitivity CSV).
- [Frozen Results and figure legends](fish_manuscript_results_and_legends.md).
- Main figures and manuscript use the static common frame (361 basins) and explicitly marked route subset (206).
- Prior to journal submission, expand full bibliographic records, verify redistribution licenses, and deposit the frozen derived data/figures with a persistent archive and checksums. Actions artifact URLs alone are not permanent archives.
