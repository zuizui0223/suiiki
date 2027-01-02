# Suiiki supervisor-review VIF and reduced-model audit v0.9
2 January 2027

This is a local follow-up calculation from the archived GitHub Actions outputs, not a new acquisition or an Actions run. It verifies the archived full-model coefficients and intervals on 361 and matched 260 basins before producing the reduced-model comparisons. See Supplementary Methods S6 and Tables S16–S18. All six focal outcomes, four fixed specifications, support sets, both periods, and nominal and Holm-adjusted tests are retained. The adjustment family for the post-hoc reduced specifications consists of six contrasts or two for the two-timing analysis; it is not the original model's Holm family. The results do not establish independent biological replication.

Input archive provenance:
- Baseline synthesis: https://github.com/zuizui0223/suiiki/actions/runs/52948705297
- Complete remeasurement: https://github.com/zuizui0223/suiiki/actions/runs/53226471345 (artifact 18446366734)
- Paired audit: https://github.com/zuizui0223/suiiki/actions/runs/53267949399 (artifact 18452259563)
- Original baseline panel/early cohort SHA values are in fish_water_remeasurement_frame.py; remeasurement SHA values in fish_water_paired_precision.py.

Reproduction:
Unpack this zip. Place the unmodified archived input CSVs at paired_work/synthesis/panel.csv, paired_work/early_spell/early_spell_panel.csv, and paired_work/remeasure_results/{basin_descriptor_support.csv,focal_effects.csv}. (Raw inputs are not redistributed in this package.) Install Python 3 with numpy, pandas and scipy. Run from zip root:
    OPENBLAS_NUM_THREADS=1 python supervisor_build/vif_audit.py
It writes the three CSVs under supervisor_build/vif/. The supplied CSVs are the actual outputs of this run.

Output:
* vif.csv: VIF for every design term on each matched exposure/model.
* water_correlations.csv: Pearson correlation of water variables, by matched exposure.
* reduced_effects.csv: all focal coefficients, intervals, VIF, predictor spread, classical and cluster SE, raw and adjusted P, and planned-direction checks.
