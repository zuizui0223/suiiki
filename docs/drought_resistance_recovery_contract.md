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
