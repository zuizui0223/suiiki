# Fish manuscript v0.9 — supervisor-review packet (2027-01-02)

**Temporal habitat configuration reveals contrasting facets of freshwater fish diversity**

Nature Communications remains the intended first submission target. This is an updated supervisor-review draft, not a submission, coauthor approval, or formal replacement for the [frozen v0.8 candidate](../fish_submission_candidate.md). It contains the original 361-basin analysis and all five main figures, plus the 24/96/240-location water remeasurement, nonoverlapping 2019–2021 and 2022–2024 exposure windows, and post hoc VIF/reduced-model audit. Independent eDNA results are excluded; authorship and administrative declarations remain to be verified.

## Manuscript and supplement

| Item | Browser-readable | Word | PDF |
|---|---|---|---|
| Main (18 pages; 5 figures) | [Manuscript](manuscript.md) | [DOCX](Suiiki_Manuscript_v0.9_supervisor.docx) | [PDF](Suiiki_Manuscript_v0.9_supervisor.pdf) |
| Supplement (12 pages; Fig. S1, new Tables S10–S18) | [Supplement](supplementary_information.md) | [DOCX](Suiiki_Supplementary_Information_v0.9_supervisor.docx) | [PDF](Suiiki_Supplementary_Information_v0.9_supervisor.pdf) |

Word and PDF are the reviewed deliverables. The Markdown is an export of the Word documents for repository browsing; visual formatting may differ. [File SHA-256 inventory](SHA256SUMS).

## Results and provenance

- 240 draws qualified 260 common basins in both three-year periods; 224 basins qualified across the matched 24/96/240 comparisons. The six focal associations maintained their original directions on common support at 96 and 240 draws, although intervals were not uniformly resolved.
- Matched 260-basin wet3 and continuity full-model VIFs increased from 4.15 and 5.36 (archived) to 8.25 and 9.74 (recent 240 draws). The calendar-repeat-by-isolation focal interaction VIF was 2.20 for recent 240 draws.
- In the two-timing sensitivity, the standardized richness-minus-locomotion contrast is +0.227 in the original 361 basins, +0.212 in historical 240 draws, and +0.373 in recent 240 draws (260 matched basins). The interaction contrast for morphology-related feeding redundancy versus distinctiveness is −0.167, −0.266, and −0.390, respectively. The historical interaction interval includes zero. These are post hoc sensitivities, not independently replicated fish assemblages.
- Raw source inputs are not redistributed here. [Remeasurement Actions](https://github.com/zuizui0223/suiiki/actions/runs/53226471345) and [paired-precision Actions](https://github.com/zuizui0223/suiiki/actions/runs/53267949399) contain the acquisition and result receipts; the local VIF analysis uses those archived results.

## Reproduce the additional collinearity analysis

- [Audit ZIP](Suiiki_VIF_audit_v0.9.zip) and [unpacked reproduction instructions](audit/README.md)
- [VIF code](audit/supervisor_build/vif_audit.py)
- [Complete reduced-model results](audit/supervisor_build/vif/reduced_effects.csv)
- [Design-matrix VIFs](audit/supervisor_build/vif/vif.csv)
- [Pairwise water-variable correlations](audit/supervisor_build/vif/water_correlations.csv)

The VIF audit was run locally against hash-verified Actions outputs. It reconstructs the frozen full-model estimates and intervals before the reductions; it has not been represented as a new GitHub Actions run. The audit preserves all tested specifications and unresolved estimates.
