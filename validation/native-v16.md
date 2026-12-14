# v16: independent residual mesh qualification

This stage adds a post-run verifier for the v15 correction proposal. The ADAN
77-segment budget mesh has a recorded 1.676025% maximum difference against the
archived synchronous 2 mm reference; the 1% gate is still open. No new native
trajectory or performance measurement is included in this change.

## Evidence and acceptance

Use the preserved current budget trajectory, its matching native log and exit
file, and a CFL profile sampled on that same current mesh. Do not rerun a
previously accepted trajectory merely to recreate a reference. Keep all
evidence outside the source tree.

The verifier checks case/inlet/reference hashes against v11/v12 records;
binds the v15 receipt to the plans, trajectories and current CFL profile by
SHA-256; independently reconstructs all P/Q/A and terminal-channel differences
and frozen-speed dyadic work; disallows coarsening or exceeding the target;
checks native topology, per-vessel cell counts, mode, initial pressure,
inventory, work and node counters. It reports failed comparison, measured work,
sampled CFL and periodicity gates instead of reporting an unconditional pass.
The measured work ratio uses actual FV cell-update counts for the same number
of cycles, not wall time. The sampled minimum CFL is not a continuous bound.
Current evidence is supplied by the caller; hashes do not establish its origin.

For the ADAN case, after generating the v15 plan and proposal JSON as in
native-v15.md, run only the new grid with the v14 native benchmark executable:

    build/boileau-loaded-network input/adan56/adan56.yaml 0.004 16 ADAN_NEW.csv \
      --balanced --strict-junction --direct-terminal --local-time 2 --reuse-junctions \
      --initial-pressure 10000 --initial-load-pressure 10000 \
      --mesh-plan adan-v15-plan.yaml --cfl-profile ADAN_NEW_CFL.csv > ADAN_NEW.log 2>&1
    echo $? > ADAN_NEW.exit

Then audit the paired trajectories (each CSV requires its same-stem log/exit):

    python tests/audit_residual_mesh.py adan validation/v13/adan-budget.yaml \
      ADAN_BUDGET.csv ADAN_BUDGET_CFL.csv ADAN_SYNC_2MM.csv \
      adan-v15-receipt.json adan-v15-plan.yaml ADAN_NEW.csv ADAN_NEW_CFL.csv \
      > adan-v16-audit.json

Exit 0 means all reported gates passed, exit 2 means a valid audit with failed
gates, and malformed or inconsistent evidence raises an error. A plan with
no additional cells is rejected to avoid duplicating calculations. The fixed
policy is the existing 4 mm to 2 mm, factor-2 benchmark; do not use this audit
to qualify a different time-integration policy or author-data reproduction.
Synthetic regression tests run via tests/test_cfl_budget.py.
