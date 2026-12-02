# Conservative continuous-duration reversal certificates

## Independent spatial frame receipt
Run [46856797165](https://github.com/zuizui0223/suiiki/actions/runs/46856797165), preparation succeeded: 90 new sites, 18 strata, minimum distance from prior 180 outlets or pilot centers 50.308195 km, minimum within new panel 53.103082 km. Same original HydroLAKES ZIP fingerprint. Sample SHA-256 c0955c1c26ff1372de2b946db61a2d5035ec3b924a264bb399dadefa7601521e. This confirms the spatial separation contract, not watershed or ecological independence. The complete frame receipt is archived in evidence/spatial_replication_frame_20261202.json. No new-site outcomes used in this side analysis.

## Mathematical certificate
Reference EOG [continuous schedule theory](https://github.com/zuizui0223/eog/blob/82ca3e5e12c36f82c8c366ea141c05ac947426ec/validation/continuous_schedule_theory_v1/README.md) and [capacity interval audit](capacity_interval_contract.md).

For each previously archived reciprocal reversal witness, the closed conservative constant-per-layer capacity interval [L,H] certifies both required orientations on known-water graphs and excludes both opposing orientations even on permissive graphs. Now let the duration allocation w satisfy 1-e <= w_i <= 1+e, sum w_i=6, with equal-duration baseline w_i=1; fixed rate v in km per normalized duration unit. If

    v(1-e) >= L and v(1+e) <= H,

all variable-budget layers lie between the two previously certified uniform budgets. Monotonicity of each layer budget in the time-expanded graph implies that both required orientations remain possible and both opposing orientations remain excluded, in every admissible duration allocation and unknown-water completion. This is sufficient even when the observed and alternative orders use DIFFERENT allocations. It does not assume a common precommitted route for all durations beyond the conservative lower-uniform-budget path existence. In fact each required orientation has a path feasible at the uniform lower budget, hence a single path suffices for the whole box; excluded orientations fail even at the uniform upper budget. The latter extreme allocations need not themselves satisfy the sum constraint: they are conservative coordinatewise bounds.

The certified symmetric tolerance at v=4 is min(1-L/4,H/4-1). For a declared tolerance e, sufficient constant-rate band is [L/(1-e), H/(1+e)] if nonempty. Its largest symmetric sufficient tolerance over rates is (H-L)/(H+L), at v=(H+L)/2. These are analytic lower guarantees, NOT exact largest robust tolerances or the EOG possible/adaptive/fixed capacity envelopes. The rate center is witness-specific, not a common fitted biological speed.

Evaluate all 136 prior witnesses and fixed reference subsets without changing them, at symmetric duration tolerances 2.5,5,10,15,20,25 percent; report fixed rate 4 and any witness-specific feasible rate separately. Also evaluate real calendar month lengths normalized to sum 6, including leap-year February; the coordinatewise test covers both snapshot-attached and slot-attached durations. This is a statement about the assumed durations assigned to satellite snapshots, not proof of uninterrupted monthly water.

No new sample or biological replication. No global prevalence, realized organism movement, exact continuous-allocation theorem novelty claim, or inference that failures of this sufficient test are impossible. Future full EOG envelope validation requires direct demand-frontier or certified variable-duration solver, not this monotone enclosure.
