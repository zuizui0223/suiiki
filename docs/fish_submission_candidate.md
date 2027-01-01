# Fish manuscript v0.8 — formal submission candidate

**Temporal habitat configuration reveals contrasting facets of freshwater fish diversity**

- Candidate designation: 2027-01-01, on the repository's main branch after [PR #2](https://github.com/zuizui0223/suiiki/pull/2).
- Target: Nature Communications, Article; manuscript candidate only, not submitted or accepted.
- Frozen scientific version: v0.8. Merge commit: [7ab4f43932c60447838cc5421da91c421dc2a896](https://github.com/zuizui0223/suiiki/commit/7ab4f43932c60447838cc5421da91c421dc2a896); source head 401cc00da1023ef85a6877ca6e0d5d007a75d23f. The merge was verified to introduce no file differences relative to the user-authorized PR head.
- 361 basins, five figures, 35 references, nine supplementary tables. No new eDNA results or new biological fits. Earlier draft versions are retained as history and their automated push triggers are retired; their manual workflows remain available.

## Canonical files

| Purpose | File |
|---|---|
| Scientific manuscript | [v0.8 manuscript](fish_manuscript_v0_8.md) |
| Supplement | [v0.8 supplementary information](fish_supplement_v0_8.md) |
| Cover letter | [v0.8 draft](fish_nc_cover_letter_v0_8.md) |
| Literature ledger | [35 references](fish_references_v0_8.json) |
| Submission files and placements | [upload guide](fish_nc_submission_uploads_v0_8.md) |
| Current reporting information | [worksheet](fish_nc_reporting_worksheet_v0_8.md) |
| Author decisions and proposed availability text | [author review and release handoff](fish_nc_author_review_20270101.md) |
| Source terms and minimum model inputs | [data rights](fish_nc_data_rights_v0_8.md), [model-input dictionary](fish_nc_data_dictionary_v0_8.md), [reproduction instructions](fish_nc_reproduction_README_v0_8.md) |
| Numerical reproduction evidence | [verification](fish_nc_reproduction_verification_20270101.md), [JSON receipt](../evidence/fish_nc_reproduction_v0_8_20270101.json) |
| Consolidated handoff receipt | [JSON receipt](../evidence/fish_nc_author_handoff_20270101.json) |

## Archive control

The canonical author-review artifact is [run 53137109636 / artifact 18399534148](https://github.com/zuizui0223/suiiki/actions/runs/53137109636/artifacts/18399534148), built from successful runs [53112704796](https://github.com/zuizui0223/suiiki/actions/runs/53112704796) and [53136299615](https://github.com/zuizui0223/suiiki/actions/runs/53136299615). It contains the editable manuscript and supplement, PDFs, five figures, figure and supplementary source data, the climate-free model-input archive, source-rights records and replay receipts. It is an author-review and submission preparation packet, not a public data repository release. GitHub Actions retention expires on 2027-04-01; maintain a separately saved copy.

The extracted author-review ZIP, SHA-256 `78ecb97f5a79f862b6a38251ed07a3c021a3f033d0894ada8f8f78e2352b6e2c`, was independently downloaded and all 122 internal inventory files verified. The manuscript source Git blob identifiers frozen at the merge commit are:

- `docs/fish_manuscript_v0_8.md`: `963406f8a7d53ce80ba9f8c928f96716d652345a`
- `docs/fish_supplement_v0_8.md`: `88d286a0e0d5b31702146626f1f7586159a69363`
- `docs/fish_nc_cover_letter_v0_8.md`: `a45236a0101a668f2dbd2b2a2f7b30d9abfe9632`
- `docs/fish_references_v0_8.json`: `e9f21684d3df411a70f436e218f79af7272a177a`
- `docs/fish_nc_reporting_worksheet_v0_8.md`: `96d0f27061511bb2d33af4b1d0535571d2327bdf`
- `evidence/fish_nc_author_handoff_20270101.json`: `b4b68af6f29a863e44c82a3928dd3d4776a6c1cb`
- `evidence/fish_nc_reproduction_v0_8_20270101.json`: `e74b8421c86d65f403b97e9222e15ad80c320adf`

The original reproduction run matched all 17,883 model-table rows; the handoff checked equality of 19 figure/table CSVs between the two packages. Reproducing the stored model results is not independent biological replication, and the source-derived trait/water/pool summaries are held fixed.

## Scope and scientific content

The central advance is the contrast between species richness, locomotion-related morphological dispersion, richness-conditioned trait packing, and feeding-related representation at comparable wet-month frequency. The main four findings and five figures are frozen. The extended-dry-spell direct standardized response contrast of roughly +0.29 is stable across pooled models; adjusted significance lies near 0.05 and disjoint-region estimates are less precise. Species inventories and satellite observations support comparative basin-scale patterns. Independent eDNA results remain excluded.

## Post-merge verification on main

- [v0.8 manuscript package, run 53141275348](https://github.com/zuizui0223/suiiki/actions/runs/53141275348): success; recreated upload files and verified v0.8 evidence inventory. [Artifact 18401348901](https://github.com/zuizui0223/suiiki/actions/runs/53141275348/artifacts/18401348901).
- [Minimum-input replay, run 53141275350](https://github.com/zuizui0223/suiiki/actions/runs/53141275350): success; 361 restored climate vectors matched (max absolute delta 4.55e-13); 17,883 supplementary rows matched (max 8.49e-13), 35 kit inventory files verified. [Artifact 18402337455](https://github.com/zuizui0223/suiiki/actions/runs/53141275350/artifacts/18402337455).
- Historical v0.4 automatic run 53141275347 failed during artifact download (server error), before its generator executed. The original successful v0.4 provenance is retained, and this historical rerun does not alter the validated v0.8 inputs or outputs. All legacy v0.2–v0.7 workflows are now manual-only.
- No changes to source manuscript, supplement, cover letter, reference ledger, reporting worksheet or the two frozen numerical receipts after the merge; Git blob equality checked for all seven files.

## Remaining submission steps

1. Corresponding author: provide approved publication names, order, affiliations, email and contributions; verify funding and acknowledgements, competing interests, related-work declarations and all-author approval.
2. Complete the current journal reporting form using the verified worksheet. Confirm author-level declaration text instead of inferring it.
3. Decide and authorize the durable data/code archive, review permitted derived-data and code licences, and verify the actual DOI or persistent identifier. Do not publish the raw sources or restricted WorldClim-derived covariates. Update the Data Availability and Code Availability statements only with real identifiers.
4. Re-export final upload documents with verified administrative details and confirmed availability wording, confirm matching five figures and nine tables, and complete the corresponding-author's submission workflow.

No public data deposit, DOI registration, preprint, journal submission, author or coauthor approval has been inferred or performed. The repository candidate designation is independent of those actions.
