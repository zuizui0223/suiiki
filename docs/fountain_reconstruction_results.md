# Fountain Creek reconstruction result and category audit

Original frozen run [48309335389](https://github.com/zuizui0223/suiiki/actions/runs/48309335389): 234/262 surveys reconstructed, 125 protocol-eligible, 53 pairs and 20 triplets. The report agrees for all 33 evaluable rows (max absolute difference 4.53e-10); 7 remain unevaluable. 11 survey dates in 2020 have consistent calendar year/month but day-of-year one lower; still quarantined. Ten surveys have duplicated focal bins; no inference from those.

The high-flow, low-flow and carryover gates are all **INSUFFICIENT_SUPPORT** (3, 1, and 20 observations respectively; carryover spans just five target years). The biological hypothesis is not tested, not rejected. See the archived exact result JSON.

## Outcome-independent schema correction
The raw audit reveals two capitalization variants of the identical target category (218 “Entire fish assemblage”, 44 “Entire Fish Assemblage”). The equality predicate mistakenly discarded the latter, independently of measured fish abundance. Normalize only outer whitespace and capitalization of this field. Preserve the original result and every design/support gate; no changes to reach, month, backpack unit, pass, channel coverage, size bins, date quarantine, flow/age-proxy definitions or estimator. Log per-year protocol support and overlapping causes of pair exclusion. Also log alternative duplicate-bin arithmetic as diagnosis only, without admitting any ambiguous survey. This rerun is a transparent schema-corrected sensitivity on the same data, not new replication.

## Category-corrected run

[51592108321](https://github.com/zuizui0223/suiiki/actions/runs/51592108321) succeeded: 168 eligible surveys across 2003–2025, 85 pairs at 12 sites, 30 triplets at 12 sites/6 target years. Exact-gage high-flow 9 pairs/5 years, low-flow 4 pairs/4 years; all three support gates still fail. Of 129 adjacent-year opportunities, 44 failed reach/month/unit matching, including 40 month and 9 unit differences (overlap). The 2022–2025 category capitalization was the sole schema correction. The original report agreement remains 33/33.

## Prespecified follow-up sensitivities (not independent replication)

Run the same frozen estimator and support gates in four distinct outputs: strict category-corrected primary, calendar-only, additive-bin-only, and combined. For calendar only, retain an entire leap-year group's calendar date only if every row is post-February, its year/month agree, and day-of-year is exactly one below the parsed calendar value; each visit must additionally have both raw tables with fully agreeing site/reach/assemblage/method/date identities. Calendar fields are unchanged, day-of-year remains flagged. For additive bins only, sum all rows for each valid size class rather than dropping repeated flags; retain the existing exact count-total reconciliation, focal identity, unique count record, no-unknown-length and taxonomy rules. All ten repeated-flag visits sum to their independently stored count total; four of five report repeats with known lengths match the published small share by summing (the fifth has NR lengths and remains excluded). This is sensitivity only because measurement-subrecord provenance remains unclear. Keep report agreement and year/protocol diagnostics; do not choose sensitivity based on biological coefficients. Exact survey-month comparisons and all support gates remain fixed.

## Sensitivity results (completed)

[51592399871](https://github.com/zuizui0223/suiiki/actions/runs/51592399871) succeeded for all four panels. Results:

| Panel | Eligible surveys | Pairs | Triplets | Triplet target years | High-flow pairs | Low-flow pairs | Report agreement |
|---|---:|---:|---:|---:|---:|---:|---:|
| Strict | 168 | 85 | 30 | 6 | 9 | 4 | 33/33 |
| Calendar | 177 | 92 | 37 | 7 | 10 | 4 | 34/34 |
| Additive | 169 | 87 | 32 | 6 | 9 | 4 | 37/37 |
| Combined | 178 | 94 | 39 | 7 | 10 | 4 | 38/38 |

All four panels fail all predeclared minimum-data gates. In the combined diagnostic 252/262 catch records reconstruct and 38/38 evaluable shares agree with the report, but only 39 matched triplets across 7 target years. No fitted carryover or high/low-flow coefficient; this is unresolved rather than a biological null. No month-matching or support threshold relaxation. Preserve the dataset as a validated size-structured catch source and prioritize another independent non-salmonid time series with more matched consecutive years and directly observed flow. 
