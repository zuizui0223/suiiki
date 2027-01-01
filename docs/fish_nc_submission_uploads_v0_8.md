# Initial submission handoff — Nature Communications

This packet is prepared for author review, not a submitted or author-approved manuscript.

## Files and intended placement

| File | Intended use |
|---|---|
| Manuscript_v0_8.docx | Main Article including five embedded figures and legends; PDF is a review alternative, not a second main manuscript |
| Supplementary_Information_v0_8.docx | Supplementary methods, results and table index |
| Cover_letter_v0_8.docx | Editor letter; remove internal author-confirmation note after completing verified details |
| Source_Data_v0_8.zip | Ten source CSVs for the five figures, with file index and checksums |
| Supplementary_Tables_v0_8.zip | Nine machine-readable supplementary tables and checksums |
| Reporting_summary_worksheet_v0_8.md | Draft factual answers; transfer into official current form and verify, not an official completed form |
| core_replay/ | Numerical verification on the same frozen analysis panel (v0.7 run 53108282627), not independent biological confirmation |

A first submission can combine manuscript text and figures in a single file up to 30 MB, with SI separately, per https://www.nature.com/ncomms/submit/how-to-submit. The Article retains five display figures and an unreferenced abstract of approximately 150 words. Formatting and journal scope were checked against https://www.nature.com/ncomms/submit/guide-to-authors and https://www.nature.com/documents/ncomms-submission-guide.pdf. Mandatory author and data details remain author tasks.

## Before the corresponding author submits

- Confirm author order, names, institutional affiliations, email, ORCID where required, contributors and authorship approval. Complete acknowledgements/funding, competing-interest declaration, and permissions. No authorship has been inferred.
- Confirm no overlapping submission; disclose related work if relevant; nominate qualified reviewers and exclusions based on author conflict checks. No reviewer nominations or exclusions have been fabricated.
- Complete official Reporting Summary using the worksheet and verify the current online submission form.
- Verify terms for original source datasets and derived redistributable minimum dataset. The original panel and early cohort are accessible in frozen Actions artifacts (temporary); do not treat those as permanent data access. Make an authorized stable deposit of the allowed data/code and document any separate source retrieval/access restrictions; update Data Availability with real persistent identifiers. Source Data and summary CSVs in this packet were already part of the frozen draft evidence. The packet does not grant redistribution rights for upstream datasets.
- The independent eDNA research is separate from this manuscript. Published eDNA literature is cited for context only.
- Scientific results frozen at v0.6. v0.7 prepared the review packet and passed numerical replay; v0.8 refines the ecological framing and adds two primary literature comparisons. No new biological fit or endpoint selection.

## Reproduction entry points

- Original static/route synthesis: run https://github.com/zuizui0223/suiiki/actions/runs/52948705297; archive 18321674190, `panel.csv`, `effects.csv`, `fits.csv`, `transfer.csv`.
- Early cohort: run https://github.com/zuizui0223/suiiki/actions/runs/52878905405; archive 18293827791, `early_spell_panel.csv`.
- Coverage sensitivity: run https://github.com/zuizui0223/suiiki/actions/runs/52950437219; archive 18324071082.
- Secondary context: run https://github.com/zuizui0223/suiiki/actions/runs/52946463788; archive 18321872542.
- Archive verification: run `scripts/fish_nc_core_replay.py --panel <panel.csv> --early <early_spell_panel.csv> --tables <tables_dir> --output <output_dir>` with the original package pins. Replay static coefficients, fits, coverage sensitivity and disjoint native-richness transfer; all results must match the frozen tables within numerical precision. No new ecological data are introduced. Use the existing provenance workflow to recover original inputs; verify rights before any redistribution.
