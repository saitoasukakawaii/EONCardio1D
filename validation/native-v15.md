# v15: residual-driven LTS mesh correction (development)

The v14 long LTS evidence leaves the ADAN 77-segment budget mesh at 1.676025% worst relative L2 difference against the synchronized 2 mm reference (1% gate open). The Matthys budget mesh passes the corresponding numerical comparison at 0.704283%. This change does not rerun those cases or alter the native PDE, R/RCR or time integration kernels.

The new offline tool consumes the **current** simulated mesh plan, its actual phase-sampled CFL profile (matching every current vessel count), and current/reference CSV waveforms. It requires the same two consecutive sampled periodicity checks as the v12/v13 planners. It ranks current P/Q/A differences, optionally expands topological neighbors, and tries full then progressively smaller integer cell additions without coarsening. The work cap is relative to the current **dyadic FV cell-update** proxy, rather than the earlier synchronous target-grid proxy. Both the predicted work cap and CFL floor must pass. Tied scores are ordered by literal vessel label. Previously accepted mesh overrides are preserved. Terminal-channel differences are reported separately and not attributed to a vessel without evidence.

Example after obtaining a phase-sampled profile for the actual v14 ADAN budget grid and extracting the preserved waveform archives:

    python tests/plan_residual_mesh.py input/adan56/adan56.yaml \
      ADAN_BUDGET.csv ADAN_SYNC_2MM.csv ADAN_BUDGET_CFL.csv adan-v15-plan.yaml \
      --current-plan validation/v13/adan-budget.yaml \
      --target-dx 0.002 --threshold 0.01 --work-ratio 1.5 --min-cfl-ratio 0.5 \
      > adan-v15-receipt.json

Do not substitute the old v13 baseline CFL profile for the budget profile: count matching intentionally rejects it. Reproduce with the v14 native runner, the new plan and the same ADAN physical parameters, cycle count, initial pressures and sampling; request a new CFL profile for another iteration. If the planned map is empty, omit the mesh-plan argument. The caller must ensure the raw CSVs are from the stated same physical case and time policy; the tool records hashes but cannot authenticate their provenance.

Qualification remains open until actual long native runs and independent inventory, periodicity and all-channel waveform audits pass. The estimated work excludes node solves and overhead; the heuristic does not guarantee a decrease in residual, mesh independence or speedup. No claim of a completed new native numerical benchmark is made here.

Unit tests are integrated into tests/test_cfl_budget.py, which is already called by the serial native CI job.
