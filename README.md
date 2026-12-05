# suiiki — Temporal ordering in dynamic aquatic landscapes

Independent macroecology project motivated by [EOG's frozen macro design](https://github.com/zuizui0223/eog/blob/82ca3e5e12c36f82c8c366ea141c05ac947426ec/validation/continuous_schedule_theory_v1/MACRO_DESIGN.md).

**Does the order of the same observed water landscapes facilitate or inhibit coherent movement opportunities, and how does it change the minimum total distance and per-window distance capacity?** This is a structural connectivity question, not an empirical animal movement or hydrological flow-rate estimate.

## Current biological primary question

Does temporal hydrological history change observed fish movement or community redistribution beyond current water availability? The structural-water analysis below is model development, not evidence of biological movement.

- [Fish community linkage](docs/fish_link_results_and_movement_pivot.md): 452 source-target pairs computed, 1,064 unique target-species intervals before endpoint filtering. Chronological features did not improve reservoir station-blocked hindcasts; Lake Ontario not evaluable. 
- [Exposure contrast diagnosis](docs/direct_movement_data_contract.md): zero certified observed-order versus alternative contrasts at both 30 and 60 m in the biological panel; only one certified static gap at 60 m. No inference of biological equivalence. Crook direct tracking source returned 403; published anonymized movement and hydrology data acquisition initiated ([run 47001989804](https://github.com/zuizui0223/suiiki/actions/runs/47001989804)). No movement effect estimated yet.
- [Grain audit receipt](evidence/grain_summary_20261202.json): original 450 selected reversal certificates reproduced at 300 m, 151 retained at 150 m and 46 at 60 m; none of the 53 initially descriptor-matched certificates retained at those budgets on finer grids. Fine-grain sensitivity limits structural claims.

- [Recorded fish-state history results](docs/fish_sequence_memory_contract.md): 148 fish, 69,425 eligible consecutive-day pairs; matched rise/fall difference +0.272 percentage points, but near-zero/nonrobust predictive improvement from 7-day discharge change. All three code policies preserved. The new analysis separates environmental inventory/order and individual-state inventory/order on identical rows, with purged water-year holdouts. No new biological effect yet and no claim of actual movement routes.

- [Individual sequence and residence controls](docs/fish_cross_system_contract.md): earlier sequence beats a loose block reference, but after duration/previous-state control only 1/4 strict earlier-order gates passes; residence controls improve all four panels. Arctic direct-position file returned HTTP 401. A common cross-study benchmark is frozen for cod and independent published carp/tench positions, not yet a replicated biological finding.

- [Federal repeat-survey macro panel](docs/federal_full_flow_results.md): generated fixed 6,044-row fish CPUE matrix; 535 nationwide finite repeat-interval candidates/157 reaches before flow linkage. Western 86/86 intervals, 24 reaches joined successfully. Actual order failed the predeclared predictive comparison with both flow inventory and reversed order. Finite-value cross-check confirmed identical western cohort.

- [Completed national fish-flow validation](docs/federal_conus_final_and_gap_contract.md): 534/535 intervals, 156/157 reaches linked; primary 448 intervals/132 new reaches. No robust chronology or morphology interaction. [Full between-survey exposure diagnostic and next global river-network frame](docs/federal_gap_results_and_rivfishtime_contract.md): 378 complete roughly annual gaps/118 reaches, joint gates still fail; federal branch frozen. RivFishTIME biological candidate frame launched; actual river-path and dynamic water-state linkage not yet verified.

## Earlier structural evidence and independent test

The [all-cell handoff audit](docs/handoff_sensitivity_contract.md) ([run 46823026275](https://github.com/zuizui0223/suiiki/actions/runs/46823026275)) completed for 52/54 exploratory sites. On matched annual pair-windows, allowing intermediate handoffs at any common wet coarse cell decreased the minimum required capacity by at least 25% for all 289 pairs. The median of window medians for v*T/D changed from 9.776 (anchor-only) to bracket [1.186,1.678] (all-cell). This is representation dependence, not a biological effect. Seven annual and two half-year windows retained at least one certified pooled-but-not-ordered pair under all-cell handoffs; no net sign versus sampled shuffled order was certified.

The [frozen independent-site order test](docs/order_holdout_contract.md) uses the remaining 126 preselected lake-outlet IDs, all 24 six-layer interior orders, the all-cell handoff model, missingness bounds, and a fixed 4 km per-layer budget. Its primary endpoint is pair-specific facilitation AND inhibition, with a separate net reach endpoint and turnover/coverage-matched reference sensitivity. The [runner](scripts/order_holdout.py) and [workflow](https://github.com/zuizui0223/suiiki/actions/runs/46825548207) are committed; outcomes were not inspected before the protocol was fixed. It does not estimate continuous-time allocation envelopes or animal swimming speeds.

The [independent test results](docs/holdout_results_20261202.md) include 125 eligible sites and 500 windows; [post-holdout directional decomposition](docs/rewiring_results_20261202.md) identified reciprocal reversals at 7 sites under the fixed 4 km budget (6 sites when both directions are known unlimited-reachable in both schedules). The [continuous capacity interval audit](evidence/capacity_interval_summary_20261202.json) succeeded for every one of the 136 selected reversal witnesses, with median certified interval width 1.104 km/layer. All seven selected sites had a witness interval at least 0.5 km wide. This evidence is conditional on the original 4 km detection panel.

The [full-panel mobility spectrum](docs/mobility_grid_contract.md) ([run 46844250139](https://github.com/zuizui0223/suiiki/actions/runs/46844250139)) searched all original 126 IDs at a frozen 12-level capacity grid from zero to unlimited, including sites without a 4 km reversal. It is a post-holdout sensitivity, not new independent replication. No global prevalence or animal speed claim.

The [completed full-panel mobility spectrum](evidence/mobility_grid_summary_20261202.json) identified 14/125 sites with certified reciprocal reversal on the fixed capacity grid, seven not identified at 4 km. Twelve sites have a capacity-only reversal; the block and descriptor-matched references identified ten and eight sites, respectively. Large outer uncertainty bounds prevent claims about prevalence or absence.

The [new spatial replication](docs/spatial_replication_contract.md) ([run 46856797165](https://github.com/zuizui0223/suiiki/actions/runs/46856797165)) targeted 90 previously unanalysed lake outlets separated by >=50 km from the original panel, pilot centers and one another. The 12-level grid and directional endpoint are frozen before new-site outcomes. This is an independent spatial panel, not independent years/sensor or a probability-weighted global sample.

The [spatial replication results](docs/spatial_replication_results_and_temporal_contract.md) succeeded for all 90 new outlets: 8 sites with capacity-only directional reversal, including 4 under the block reference across two continents (gate passed) and 2 under the descriptor-matched reference on one continent (gate failed). The [matched-reference diagnosis](docs/matched_gate_diagnostic_results.md) confirms restricted eligibility and substantial unresolved uncertainty; the failed gate is retained. [Historical temporal replication](docs/historical_replication_results_and_grain_contract.md) uses the same 90 outlets in 2018–2020 with no threshold changes. The corrected [run 46866320480](https://github.com/zuizui0223/suiiki/actions/runs/46866320480) analyzed 89 outlets; the block gate passed (3 sites, two continents) and matched gate failed (1 site, one continent). The prior zero-data 404 run was not evaluable. Different processing editions confound ecological changes across eras. The [spatial-grain sensitivity](https://github.com/zuizui0223/suiiki/actions/runs/46890400559) tests all certified capacity-only witnesses in the modern and historical replication panels at nominal 300, 150, and 60 m, keeping training-selected endpoint footprints. Separately, [continuous-duration certificates](docs/duration_certificate_results.md) are sufficient bounds on the original selected witness panel, not new independent results.

## Earlier analysis
- [EOG-aligned analysis contract](docs/eog_schedule_macro_contract.md): fixed equal-duration layers, pooled shortest distance U, chronological shortest distance D, minimum maximal per-layer demand v*, separate reachability outcomes, conditional whole-snapshot and block shuffles, missingness bounds.
- [Schedule runner](scripts/schedule_macro.py), [workflow](https://github.com/zuizui0223/suiiki/actions/runs/46818004066): synthetic oracle checks and the first-wave lake sample.
- [Global frame](docs/global_frame.md): 184,855 eligible lake outlets, 180 frozen stratified windows, 54 first-wave and 126 originally held-out (125 analyzed successfully). The first wave is exploratory; no outcome-dependent replacement.
- Earlier 30 m physical-turnover and unweighted temporal graph results remain secondary: [pilot](docs/pilot_results_20261202.md), [first global-wave contract](docs/global_wave_contract.md), [run](https://github.com/zuizui0223/suiiki/actions/runs/46816483869). Different estimands; do not pool results.

Inputs: JRC Global Surface Water Monthly History v1.5 (2022–24), 2022 anchor selection, 2023–24 evaluation, HydroLAKES v1 sample frame. The schedule runner uses declared 10x10 native-pixel blocks and 4-neighbor distances. No data are unknown, not dry. The continuous-duration EOG theorem is a reference for future small-frontier checks, not yet a global solver or an executed macro result.

```sh
pip install -r requirements.txt
python scripts/schedule_macro.py --self-test
python scripts/schedule_macro.py --shard pilot --out schedule
```

Sources: EC JRC/Google; Pekel et al. (2016), doi:10.1038/nature20584. HydroLAKES: Messager et al. (2016), doi:10.1038/ncomms13603. Public COG mirror: https://source.coop/epoch/jrc-global-surface-water-monthly . No raw remote sensing rasters are redistributed.
