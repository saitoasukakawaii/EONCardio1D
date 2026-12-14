# v17: preflight and single-candidate execution

The v16 verifier now exposes the same independent baseline/proposal preparation
used before and after a candidate run. This is execution infrastructure, not a
new numerical trajectory. ADAN's 1.676025% comparison remains above the 1%
gate; the already-qualified Matthys budget case should not be rerun.

First create a v15 proposal from the archived **actual current grid** CSV,
its matching CFL profile and the v12 fine reference. Use a new output directory
whose parent exists. From the repository root:

```sh
python tests/run_residual_mesh.py adan validation/v13/adan-budget.yaml \
  ADAN_BUDGET.csv ADAN_BUDGET_CFL.csv ADAN_SYNC_2MM.csv \
  adan-v15-receipt.json adan-v15-plan.yaml /path/to/new-candidate \
  --preflight-only
```

This does not launch the solver. It independently checks the archived reference
and case hashes, current inventory, native mesh and log, periodicity, proposal
residuals and dyadic budget. If the baseline already satisfies the comparison
gate or the proposed mesh is unchanged, it refuses to run. The baseline profile
must match its actual mesh. If the old archive lacks the profile, do not substitute
another mesh's profile or claim the evidence is available.

To execute, replace `--preflight-only` with
`--executable build/boileau-loaded-network`. The script exclusively creates the
output directory, records the exact command and input/executable hashes, and
runs the native serial factor-2 balanced/strict/direct/reuse policy once.
It saves `candidate.csv`, `candidate-cfl.csv`, `candidate.log`,
`candidate.exit` and `preflight.json`. On successful process exit it
runs the v16 independent audit and writes `audit.json`. Exit 0 indicates all
v16 gates passed, 2 indicates an audited numerical gate failure, and 3 indicates
native process failure. Invalid inputs, interrupted execution and malformed
evidence may instead produce an exception and no audit JSON. Logs and partial
outputs remain available; an existing directory is never overwritten or
automatically restarted.

Re-audit preserved successful outputs using `tests/audit_residual_mesh.py`
and the same inputs, without rerunning the candidate. Use distinct directories
for distinct planned meshes. This is not global deduplication across directories
or authentication of external evidence. No native run, ADAN gate closure,
clinical validation or wall-clock acceleration is claimed by v17.
