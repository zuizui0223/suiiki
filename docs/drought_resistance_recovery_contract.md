# Independent fish drought dynamics: source gate and time-scale separation

## Close McRae acquisition

Run 47730185461: both official Andrews catalogs returned 200; all advertised download responses were nonmatching payloads (registration/data-access pages), none matched pinned CSV bytes and MD5. Previous EDI run 47730037313 returned 403. No raw data acquired; no area/depletion/recapture result. Do not automate registration, bypass access, or retry same routes. Full receipt in evidence/mcrae_access_closure_20261207.json. The four original public CSVs can be analyzed later if legitimately supplied.

## Evidence that constrains the hypothesis, not new repository estimates

- Matsuzawa & Mori (2026), doi:10.3825/ece.25-00025, field flow manipulation at 12 pools: counts increase under low flow in spring/summer, not winter; composition changes despite no detected richness difference. Direct seasonal evidence; pool counts are not whole-reach abundance. Supplemental material listed, raw files not verified.
- Hodges & Magoulick (2011), doi:10.1007/s00027-011-0206-7: mark-recapture supports pool-directed movement for creek chub and highland stoneroller, but survival benefit differs and bigeye shiner does not show the same pattern. No raw data verified.
- Vander Vorste et al. (2020), doi:10.1111/gcb.15116: 19,666 tagged hatchery juvenile coho salmon, seven years; 47% of pool observations during drought classified as refuges versus 80% outside drought. Reported survival heterogeneous; data available upon request, not independently acquired. Do not treat these repeated pools as independent replicates or combine counts with our CPUE analyses.
- Kelly & Bruckerhoff (2024), doi:10.1111/fwb.14351: pre/post drying fish density did not differ detectably, isolated-pool sites retained greater richness than fully dry sites. Prior publication, no verified raw deposit.

The useful distinction is short-term concentration (density/CPUE), local demographic maintenance (abundance or survival), and recovery after restored connectivity (re-detection or abundance). A refuge can concentrate fish while survival falls. No claim that time scale alone explains differences among systems.

## One new source, independently published estuarine time series

Mahardja et al. (2021), Ecological Applications 31:e02243, doi:10.1002/eap.2243. Pinned public Figshare version 3, doi:10.6084/m9.figshare.12855581.v3. The paper covers multiple drought events across ~50 years, with different sampling programs for pelagic and littoral fish. Published results already show lower pelagic resistance and heterogeneous recovery; reproducing their direction alone is not novelty.

Source gate: obtain version-specific metadata, download only listed files with size/MD5 verification, inspect CSV/workbook/zip inventory and author code as text, never execute untrusted code. No ecological estimates before verified source/schema. New question conditional on source support: quantify paired species/event drought resistance and subsequent recovery relative to pre-drought baselines, explicitly separate ongoing declines from recovery, retain non-recovery events, and compare habitat-guild response using species and event units rather than treating years or sampling records as independent. Do not conflate habitat guild with sampling program (gear/time period); any contrast between programs is descriptive unless common support exists. Estuary annual response is not direct river-drying/area/movement evidence. No new ecology estimate at commit. Do not reopen the failed federal chronology models or present an estuary contrast as a direct replication of Rio Grande density.

## Source acquisition diagnostics

Run 47736044938 resolved dataset version 3 but failed before data fetch because the API field is download_url (documented snake case), not downloadUrl. Run 47736143898 confirmed all six IDs, sizes, and MD5s; the year classification workbook passed byte verification and its Sheet2 contains exactly 51 years (1967–2017), five drought cycle IDs in Pre/Drought/Recovery. The beach-seine archive itself also passed its published byte size and MD5 before the expanded-archive size guard stopped inspection. Do not relax the compressed total budget or skip source hashes. Instead use archive central-directory metadata (bounded declared size) and stream first 100 CSV rows / limited text bytes for schema inspection, with no full extraction. Pin all six exact source identities. The Figshare API license fields are null; no raw files redistributed. A verified hydrology classification is not yet a fish recovery result.


## Verified data and fixed new biological comparison

Run 47736422226 completed: all six files matched the published sizes and MD5. Source SHA-256s, archive CRCs, table previews and exact column names archived. Legacy encoding in station check and old FMWT matrix required cp1252; raw bytes unchanged. Both sampling programs have event identities and fish detection records. Source metadata distinguishes the older all-size matrix from the original paper's later length-filtered models.

Freeze a new descriptive endpoint before reading full fish outcomes: same station/month observations during pre/drought/recovery, observed detection frequency (not occupancy or CPUE). Use FMWT Sample.csv + Date.csv as actual sampling frame, Catch.csv + exact organism code lookup (all recorded sizes); select listed 111-type index stations and September–December, exclude invalid error flags and invalid catch samples. Explicitly count sample rows without catch. DJFMP uses source code SEIN, gear condition 1, regions 1–5, 1995–2017, station/date/time event key, exact source taxonomy code matches, at least one valid count record. Exclude missing focal counts, no invented zero for unsampled dates. No merging of similarly named station IDs. This is not a reproduction of the original juvenile-filtered Bayesian analysis.

Within each drought event and sampling program, use station-months measured in all globally observed years in the three author-defined phases (minimum five stations); retain separately a >= half years per phase sensitivity. Each observed year has equal weight within stratum and each stratum equal weight within phase. Report missing globally scheduled years, station/strata/sample coverage; no outcome-dependent selection. The primary shared calendar is September–December and drought cycles 3–5. All five FMWT cycles and DJFMP all-months sensitivity also retained, no gear-pooling. Compute phase detection frequencies P, D, R, D/P and R/P if P>0; if D<P, (R-D)/(P-D), state full restoration R>=P, partial rebound D<R<P, no rebound R<=D. Zero baseline is explicit, no pseudocount. These are new matched-support diagnostics, not independent replication of the published result; the two programs confound habitat with gear and taxonomic composition, and unequal phase durations and long-term trends may confound recovery. Shared Splittail is separately retained for comparison. No p-values or inference of individual movement, local density, true survival, or geometry. The original paper already analyzes drought resistance/recovery; novelty is only the explicit matched-support and conditional rebound-versus-restoration diagnostic. Need independent systems before generalization.


## Completed first matched-station comparison

Run [47737123178](https://github.com/zuizui0223/suiiki/actions/runs/47737123178) succeeded; original taxonomy gate corrected to retain all four age-specific Morone saxatilis codes (all-size endpoint). DJFMP Mississippi Silverside unresolved, omitted (not coded zero); six taxa per program, eleven unique species across programs including shared Splittail. FMWT 18,365 valid tows at 111 stations, DJFMP 36,085 valid station/date/time events at 51 stations. FMWT had 2,360 samples with no catch row, treated as completed tows under original contract, not assumed absent surveys. Exact no-catch coding still merits independent metadata check. Early FMWT lacks 1974 and 1979; not imputed. For the shared late three cycles, FMWT all-year station-month support 104–111 stations; DJFMP 30–33.

| Primary/sensitivity | Median D/P | Median R/P | Declined | Rebounded | Restored |
|---|---:|---:|---:|---:|---:|
| FMWT fall, all years | 0.531 | 0.699 | 18/18 | 11/18 | 7/18 |
| FMWT fall, half each phase | 0.532 | 0.713 | 18/18 | 11/18 | 7/18 |
| DJFMP fall, all years | 1.047 | 1.101 | 9/18 | 1/9 | 1/9 |
| DJFMP fall, half each phase | 1.098 | 1.225 | 7/18 | 1/7 | 1/7 |
| DJFMP all months, all years | 0.927 | 1.085 | 10/18 | 9/10 | 2/10 |
| DJFMP all months, half each phase | 0.878 | 1.090 | 11/18 | 10/11 | 3/11 |

The strong fall versus all-months discrepancy is not an independent replication (overlapping records), and conditional rebound denominators differ. Ratios are medians of species-cycle ratios, not aggregate trajectories; exact sign categories include tiny changes. In particular, high observed resistance does not imply rapid rebound in a different subset of declined cases. FMWT and DJFMP differ in gear, habitat and taxa; neither comparison is causal. Archive exact logged receipt and all primary rows in evidence/estuary_drought_recovery_20261207.json. Full prior results retained in artifact 16023668430.

## Fixed-site seasonal diagnostic (post-result)

Because seasonal coverage changes the DJFMP recovery classification, compare nonoverlapping, equal-length Jan–Apr, May–Aug and Sep–Dec blocks in the same six resolved taxa, same gear, cycles 3–5. Reuse existing artifact for paired fall-vs-all-months state and sign changes rather than refitting. Validate artifact full frame/support/summaries and exact primary rows against archive. New seasonal comparison uses exact pinned DJFMP and hydrology files, existing beach loader and exact frame receipt equality. Fix site membership within each cycle across all three blocks: primary >=2 of four complete months per block in every observed year, sensitivity all four months; at least five sites. Equal years within month, months within station, stations within block. Report absolute changes in observed detection frequency, not ratios alone; 1 percentage point sign sensitivity is a descriptive scale check, not a biological threshold. All three cycles and six taxa retained when support permits; no seasonal window tuning. Archive candidate taxonomy rows for unresolved silverside without changing focal species. The blocks are not independent experiments, season could change detectability/life stage and relative composition, not establish demographic compensation. No inference of recovery lag or water connectivity from these observations. If this diagnostic resolves no recurrent pattern, stop rather than further tune this system.


## Completed fixed-site seasonal diagnostic

Run [47738336597](https://github.com/zuizui0223/suiiki/actions/runs/47738336597) succeeded. Prior artifact and raw-derived DJFMP frame exactly matched the archived successful receipt. Primary common-site rule (>=2 of 4 complete months in each calendar block, each observed year) retains 20, 28 and 19 stations for cycles 3, 4 and 5. The stricter complete 12-month rule retains 2, 11 and 3 stations, so only cycle 4 passes the five-site minimum; do not describe that sensitivity as three-event replication.

For the primary matched sites and all 18 species-cycle pairs:

| Block | Median drought change (pp) | Median recovery change (pp) | Declined | Rebounded among declines | Declined >=1pp | Rebounded >=1pp among substantive declines |
|---|---:|---:|---:|---:|---:|---:|
| Jan–Apr | +0.69 | +2.13 | 8 | 5 | 7 | 4 |
| May–Aug | -1.37 | +6.37 | 11 | 10 | 9 | 8 |
| Sep–Dec | +0.79 | +0.17 | 4 | 0 | 2 | 0 |

11/18 pairs show both positive and negative drought-to-recovery detection changes across the three nonoverlapping blocks. Seven of 18 show both signs at >=1 pp absolute change. Under strict 12-month support (cycle 4 only), 5/6 show opposite signs; 3/6 at >=1 pp. Earlier overlapping fall-vs-all-month comparison also changes state for 11/18, with recovery sign change 9/18 (4/18 opposite signs both >=1 pp); half-each-phase sensitivity 11/18, 8/18, 5/18 respectively. Conditional rebound denominators differ across seasons; report unconditional paired sign contrasts as well.

Chinook salmon is a recurring example across all three cycles on primary fixed sites: Jan–Apr recovery change +14.10, +16.12, +22.06 pp, May–Aug +8.90, +8.74, +5.18 pp, Sep–Dec -1.76, -1.51, -4.65 pp. This is observed occurrence on sampled occasions, not tracked movement, measured cohort survival, or demonstrated demographic restoration. Seasonal life stage, timing, habitat use, environmental conditions and detection may all contribute. A fish's drought/recovery classification depends on when it is surveyed; one calendar-averaged recovery value can mask opposing responses. This is a post-result diagnostic in one estuary, with repeated taxa and cycles, not an independent replication or proof of universal seasonal mechanism. No new p-values. No further seasonal window or threshold tuning. Source taxonomy audit identifies only inland silverside MSS (Menidia beryllina) and unidentified silversides SIL; do not silently replace the previous unresolved Menidia audens label or claim analysis of all original paper taxa. The frozen six resolved taxa remain the comparison set. Archive complete logged receipt in evidence/estuary_seasonal_recovery_20261207.json.

Next diagnostic uses recorded size structure, not a new seasonal window or inferred stock: [Chinook size-event decomposition](estuary_chinook_size_contract.md).
