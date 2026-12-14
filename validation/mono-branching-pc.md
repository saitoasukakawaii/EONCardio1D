# MONO-09i: native branching preconditioner qualification

MONO-09h qualified sparse endpoint condensation on native chains. This
increment extends the frozen linear comparison to generated, complete
binary and ternary vessel trees, including internal node degrees 3 and 4.
The solver equations, preconditioner defaults and numerical tolerances
are unchanged. This is a native solver benchmark, not a physiological
network reproduction or a nonlinear long-time stability certificate.

## Cases and coupling

Every vessel has five finite-volume cells. The root inlet connects to
0D storage `a`; every leaf outlet connects to the same 0D storage `b`.
A resistance returns flow from `b` to `a`. The model has six 0D DOFs.
The native port IDs and orientations are checked against the complete
root/leaf set. Bindings are deliberately reversed before construction
to exercise canonicalization and shared-storage accumulation.

| Tree | Depth | Vessels | External ports | Internal junctions | Endpoint rows |
|---|---:|---:|---:|---:|---:|
| Binary | 1 | 3 | 3 | 1 | 6 |
| Binary | 3 | 15 | 9 | 7 | 42 |
| Binary | 6 | 127 | 65 | 63 | 378 |
| Ternary | 1 | 4 | 4 | 1 | 8 |
| Ternary | 2 | 13 | 10 | 4 | 32 |
| Ternary | 4 | 121 | 82 | 40 | 320 |

Depth counts child-vessel levels after the root vessel. Each topology is
tested at 0.5 and 2 times its committed-state CFL step. The same smooth
frozen state, manufactured solution, RHS, variable/residual scales and
GMRES controls are used by every eligible preconditioner:

- `cellJacobi`
- `vesselTridiagonal`
- `vesselSchur`
- `junctionSchur` when the endpoint system has at most 256 rows
- `junctionSparseSchur`

The large cases have four eligible options; no dense junction inverse
is attempted outside its existing limit. A smoke run contains 12 cases
and 56 PC samples. The optional extended mode repeats each sample three
times, rotating execution order, for 168 samples.

## Numerical and state gates

The existing frozen-linear helper recomputes the true residual and the
known-solution error after physical recovery. Relative limits remain
`2e-9` and `5e-6`, respectively. Small trees also compare the dense and
sparse coupled inverse on the same RHS, outside timed sections, with
relative difference at most `2e-10`.

The known-direction JVP is checked by an independent volume-weighted sum
of its equations: 1D area rows weighted by `dx * 1e6 / dt`, plus the two
0D storage rows, minus the external-volume ledger row. This must equal
the corresponding known inventory direction divided by `dt`. The defect
is normalized by the sum of absolute terms on both sides and must not
exceed `5e-12`. This checks aggregate exchange with the shared storage;
it does not impose a zero-volume-change condition on a frozen candidate.

Sparse endpoint rows and local setup solves must match the topology.
Reduced/factor entries must fit the existing 2,000,000-entry budget.
Fill is measured without assuming a universal entries-per-row bound.
Every sample checks that the committed checkpoint is unchanged and no
trial state remains before reporting success.

## Reproducible receipts

The new target `native-branching-pc-benchmark` is registered in CTest.
The [branching workflow](../.github/workflows/branching-pc.yml) runs strict
Serial/OpenMP builds with the pinned 0D source used by MONO-09h. It saves
raw CSV, numerical logs, source hashes, commit IDs and runner/compiler
context. The CSV includes setup/solve/inverse/JVP times, iteration and
call counts, sparse storage counts, errors and checkpoint status.

`tests/audit_branching_pc.py` validates the complete declared case/PC
matrix, unique samples, topology counts, shared frozen context, finite
values, numerical gates and storage/call accounting. It is a receipt
audit and does not independently re-solve the numerical problem.
Its JSON output includes the raw CSV SHA256 and median timing observations.
Timing values never decide acceptance or assert a general speedup.
Auditor tests reject missing/duplicate rows, malformed schemas, nonfinite
values, inconsistent metadata and stale successful output after failure.

```bash
ctest --test-dir build -R '^native-branching-pc-benchmark$' --output-on-failure -V
python3 tests/test_audit_branching_pc.py
python3 tests/audit_branching_pc.py build/branching-pc-benchmark.csv \
  --json build/branching-audit.json
```

For repeated timing observations, use `--extended` explicitly or the
workflow-dispatch input. Standard PR qualification executes the smoke
matrix once per build mode. Current CI checks and raw artifacts determine
the native qualification status; static case definitions are not results.
