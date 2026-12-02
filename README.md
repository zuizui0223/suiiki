# suiiki — Temporal ordering in dynamic aquatic landscapes

Independent macroecology project motivated by [EOG's frozen macro design](https://github.com/zuizui0223/eog/blob/82ca3e5e12c36f82c8c366ea141c05ac947426ec/validation/continuous_schedule_theory_v1/MACRO_DESIGN.md).

**Does the order of the same observed water landscapes facilitate or inhibit coherent movement opportunities, and how does it change the minimum total distance and per-window distance capacity?** This is a structural connectivity question, not an empirical animal movement or hydrological flow-rate estimate.

## Latest evidence and independent test

The [all-cell handoff audit](docs/handoff_sensitivity_contract.md) ([run 46823026275](https://github.com/zuizui0223/suiiki/actions/runs/46823026275)) completed for 52/54 exploratory sites. On matched annual pair-windows, allowing intermediate handoffs at any common wet coarse cell decreased the minimum required capacity by at least 25% for all 289 pairs. The median of window medians for v*T/D changed from 9.776 (anchor-only) to bracket [1.186,1.678] (all-cell). This is representation dependence, not a biological effect. Seven annual and two half-year windows retained at least one certified pooled-but-not-ordered pair under all-cell handoffs; no net sign versus sampled shuffled order was certified.

The [frozen independent-site order test](docs/order_holdout_contract.md) uses the remaining 126 preselected lake-outlet IDs, all 24 six-layer interior orders, the all-cell handoff model, missingness bounds, and a fixed 4 km per-layer budget. Its primary endpoint is pair-specific facilitation AND inhibition, with a separate net reach endpoint and turnover/coverage-matched reference sensitivity. The [runner](scripts/order_holdout.py) and [workflow](https://github.com/zuizui0223/suiiki/actions/runs/46825548207) are committed; outcomes were not inspected before the protocol was fixed. It does not estimate continuous-time allocation envelopes or animal swimming speeds.

## Earlier analysis
- [EOG-aligned analysis contract](docs/eog_schedule_macro_contract.md): fixed equal-duration layers, pooled shortest distance U, chronological shortest distance D, minimum maximal per-layer demand v*, separate reachability outcomes, conditional whole-snapshot and block shuffles, missingness bounds.
- [Schedule runner](scripts/schedule_macro.py), [workflow](https://github.com/zuizui0223/suiiki/actions/runs/46818004066): synthetic oracle checks and the first-wave lake sample.
- [Global frame](docs/global_frame.md): 184,855 eligible lake outlets, 180 frozen stratified windows, 54 first-wave, 126 not yet analyzed. The first wave is exploratory; no outcome-dependent replacement.
- Earlier 30 m physical-turnover and unweighted temporal graph results remain secondary: [pilot](docs/pilot_results_20261202.md), [first global-wave contract](docs/global_wave_contract.md), [run](https://github.com/zuizui0223/suiiki/actions/runs/46816483869). Different estimands; do not pool results.

Inputs: JRC Global Surface Water Monthly History v1.5 (2022–24), 2022 anchor selection, 2023–24 evaluation, HydroLAKES v1 sample frame. The schedule runner uses declared 10x10 native-pixel blocks and 4-neighbor distances. No data are unknown, not dry. The continuous-duration EOG theorem is a reference for future small-frontier checks, not yet a global solver or an executed macro result.

```sh
pip install -r requirements.txt
python scripts/schedule_macro.py --self-test
python scripts/schedule_macro.py --shard pilot --out schedule
```

Sources: EC JRC/Google; Pekel et al. (2016), doi:10.1038/nature20584. HydroLAKES: Messager et al. (2016), doi:10.1038/ncomms13603. Public COG mirror: https://source.coop/epoch/jrc-global-surface-water-monthly . No raw remote sensing rasters are redistributed.
