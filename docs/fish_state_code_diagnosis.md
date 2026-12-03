# Public movement code discrepancy — technical diagnosis

The frozen flow history run [47008624195](https://github.com/zuizui0223/suiiki/actions/runs/47008624195) passed all synthetic tests and source fingerprint checks, but correctly stopped before fitting any model: the public fish file has 13 nonmissing Location labels versus 12 physical zones reported by Tonkin et al. (2022), DOI 10.1002/ecs2.3916. Earlier receipt incorrectly suggested 13 labels included missingness; its total 13 distinct nonmissing labels was the correct count. No history effect or matched comparison was calculated.

The date format is resolved without guessing: all 2683 distinct fish dates fit day/month/year and only 1056 fit month/day/year; all 3055 gauge dates use ISO year-month-day. Both full dataset parses are unique. 

Audit actual published categorical labels and aggregate frequencies using the same frozen source MD5, without recovering withheld location data. Do not assign meaning to a numeric code by frequency or chronology, or interpret a missing/outside/dead status as a physical zone. Require a defensible source-supported convention before a biological transition analysis. If an extra code remains undocumented, retain it as unknown and distinguish sensitivity analysis of released codes from actual zone movement; never use a result-driven selection of excluded code. All original model choices remain fixed until this technical issue is resolved. This is not a biological negative result.

Source: original article https://doi.org/10.1002/ecs2.3916 describes 12 movement zones and explicitly withholds specific location data. Public source DOI 10.6084/m9.figshare.16945750.v1. No geographic crosswalk will be attempted.
