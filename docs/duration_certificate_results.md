# Continuous-duration audit results (2026-12-02)

Executed [run 46857472639](https://github.com/zuizui0223/suiiki/actions/runs/46857472639), code commit 6090801fb8e47f4e1a3a2fd319f6a018ecb69f79. All tests passed and all 136 previously selected reciprocal reversal witnesses were recovered. No new raster acquisition. See [contract](duration_certificate_contract.md).

Using the same conservative constant-capacity interval [L,H] for each witness, all duration vectors with fixed sum 6 and individual durations in [1-e,1+e] satisfy the direction reversal certificate if v(1-e)>=L and v(1+e)<=H. This suffices even when the observed and alternative orders use different allocations. It is not an exact maximum tolerance or exact adaptive envelope.

- Actual calendar month lengths, normalized to sum 6, certify 128/136 selected witnesses at v=4, across all 7 sites.
- Fixed-rate symmetric certified tolerance median: 7.2265625%.
- Witness-specific centered-rate sufficient tolerance median: 13.1931166%. This is not a common fitted rate or biological speed.
- At +/-10% duration uncertainty: 60 witnesses, 4 sites at v=4; 105 witnesses, 6 sites using a witness-specific sufficient rate band.
- At +/-20%: 8 witnesses, 2 sites at v=4; 48 witnesses, 4 sites using witness-specific sufficient rate bands.
- Matched capacity-only subset: 69/73 witnesses across 3 sites certify actual month lengths at v=4; 32 witnesses across 3 sites certify +/-10% at that rate.

Counts are conditional on selected prior 4-km reversal witnesses, not independent replicates or population prevalence. A failed sufficient certificate leaves the result unresolved; it does not demonstrate loss of reversal. The duration allocation is an abstraction of snapshots, not continuous hydrological observations. Raw summary: [JSON](../evidence/duration_summary_20261202.json).
