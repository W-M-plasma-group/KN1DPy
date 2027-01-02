# Numerical development status

## Scope

This branch contains the internal CENTER collision-accounting boundary, selected-method outer output/remapping support, physical wall and boundary handling, vectorized independent spatial operations, and associated numerical coverage. Reproducible C-Mod campaign configuration and drivers are retained under `diagnostics/final_grid_sensitivity/`; generated run products are intentionally not committed.

## Regression status

The established regression result is **648 passed, 4 skipped**, with one known MAST-U `GammaxH` snapshot discrepancy. This result is recorded as prior verification and was not rerun during commit preparation. The known snapshot difference remains documented and was not resolved by changing snapshots.

## Deferred items and open numerical findings

- The blocked full collision-kernel memory optimization is deferred. Its memory reduction is promising, but strict numerical equivalence against the frozen production kernel remains unresolved. The production dense collision matrices and current production builders are retained.
- The molecular `H2_P_CX` gain/loss particle-moment mismatch remains unresolved in the saved final-grid evidence (relative gain/loss mismatch reached approximately 0.541 in the 12/6 HYBRID case). No collision operator, correction factor, or conservation tolerance was changed to address it.
- Remaining conservation residuals are reported diagnostically, not treated as proof of a production defect without a corresponding derivation. No numerical formulation changes are included to force cancellation.

## Reproduction pointers

The C-Mod input is `examples/C-Mod/input/cmod_test_in.sav`; the base configuration is `examples/C-Mod/python_output/config.toml`. Campaign orchestration and frozen-source provenance are in `diagnostics/final_grid_sensitivity/run_campaign.py`, `freeze_source.py`, and `source_manifest.json`. `export_balance_tables.py` and `analyze_final_grid.py` rebuild diagnostics from saved run states. Simulation outputs, raw balance states, archives, and profiling data are deliberately excluded from this commit.
