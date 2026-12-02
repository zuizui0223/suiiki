# Matched-reference gate diagnosis — executed results

[Run 46864719557](https://github.com/zuizui0223/suiiki/actions/runs/46864719557) completed successfully using frozen spatial replication artifacts only. All 90 IDs and original matching criteria were verified; matched pair certificates exactly reproduced as the subset of all-23 certificates for eligible reference orders.

- 28/90 sites (79/360 windows) had at least four descriptor-matched alternative orders. Eligible sites: Africa 13, Asia 2, Europe 0, North America 0, Oceania 4, South America 9.
- 8 sites had a capacity-only reciprocal reversal under all alternatives; 7 had at least one eligible matched window, but only 2 had a certified reversal within the actual matched window and alternative.
- Across budgets, 91 distinct certified site-window-alternative comparisons: 9 eligible and matched; 5 individually matched but fewer than four matched alternatives in the window; 13 eligible-window but alternative unmatched; 64 ineligible-window and alternative unmatched. These are comparisons, not independent replicates.
- For the 77 unmatched certified comparisons, Jaccard tolerance failed 66 times and net area-change tolerance 77 times (nonexclusive). Coverage tolerance did not fail. This shows that exclusion by descriptors matters, but does not prove that area or turnover is the causal driver of the directional effect.
- Among 28 matched eligible sites, 2 had a certified capacity-only reversal, 11 additional sites remained unresolved under the outer necessary bound, and 15 had no outer candidate on the known common unlimited-reachable panel over the tested grid. The bound is not joint feasibility; it is conditional on that fixed pair panel.

The modern matched replication gate remains FAILED; the block gate passed. Do not relax matching or claim the mechanism is independent of water-area change. The independent temporal panel (2018 training; 2019–20 evaluation) is frozen in [contract](spatial_replication_results_and_temporal_contract.md), not a rescue test. Same sites and sensor family, no population prevalence or animal movement inference.

Raw [diagnostic JSON](../evidence/matched_gate_diagnostic_20261202.json).
