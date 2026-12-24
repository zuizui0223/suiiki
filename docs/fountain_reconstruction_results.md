# Fountain Creek reconstruction result and category audit

Original frozen run [48309335389](https://github.com/zuizui0223/suiiki/actions/runs/48309335389): 234/262 surveys reconstructed, 125 protocol-eligible, 53 pairs and 20 triplets. The report agrees for all 33 evaluable rows (max absolute difference 4.53e-10); 7 remain unevaluable. 11 survey dates in 2020 have consistent calendar year/month but day-of-year one lower; still quarantined. Ten surveys have duplicated focal bins; no inference from those.

The high-flow, low-flow and carryover gates are all **INSUFFICIENT_SUPPORT** (3, 1, and 20 observations respectively; carryover spans just five target years). The biological hypothesis is not tested, not rejected. See the archived exact result JSON.

## Outcome-independent schema correction
The raw audit reveals two capitalization variants of the identical target category (218 “Entire fish assemblage”, 44 “Entire Fish Assemblage”). The equality predicate mistakenly discarded the latter, independently of measured fish abundance. Normalize only outer whitespace and capitalization of this field. Preserve the original result and every design/support gate; no changes to reach, month, backpack unit, pass, channel coverage, size bins, date quarantine, flow/age-proxy definitions or estimator. Log per-year protocol support and overlapping causes of pair exclusion. Also log alternative duplicate-bin arithmetic as diagnosis only, without admitting any ambiguous survey. This rerun is a transparent schema-corrected sensitivity on the same data, not new replication.

