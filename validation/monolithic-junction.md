# MONO-11: short nonlinear multi-junction qualification

The packed endpoint factors in [MONO-09j](mono-packed-endpoint.md) were
qualified on manufactured inverses, native frozen linear systems, and the
existing one-vessel nonlinear storage loop. This check extends the
nonlinear solve and joint transaction coverage to actual internal junctions.
It does not change the solver, preconditioner defaults, or acceptance gates.

## Scope

`tests/native_monolithic_junction.cpp` uses elastic arterial fixtures with
one cell per vessel and conservative internal junctions. It covers a
three-vessel chain with two internal junctions, a bifurcation, a
trifurcation, and a two-inlet confluence.
Each topology is run with both assignments of its external inlet/outlet
ports to two 0D storage nodes. Multiple ports can share a storage node.
The 0D model includes a return resistance and an external-volume ledger.

Each fixture advances three backward-Euler steps of 1e-4 s. At every
accepted state it compares cell Jacobi, vessel tridiagonal, vessel Schur,
dense junction Schur, and sparse junction Schur solves. Nonzero junction
cross entries and nonempty sparse endpoint factors are required, so the
new checks exercise the correction rather than its zero-junction fallback.

The checks use the existing numerical gates:

- Re-evaluate the complete physical residual and require its scaled
  infinity norm to be at most 1e-10 for every converged candidate.
- Compare preconditioner roots with the cell-Jacobi reference within
  2e-8 times the prescribed state scales.
- Independently sum vessel-cell volumes and the two storage volumes,
  accounting for the external ledger, and require the existing 1e-7 mL
  absolute total-volume tolerance.
- Require solves and frozen inverse applications to preserve accepted
  state. Reject an altered candidate and a stale candidate without
  changing either domain or leaving a prepared trial.
- Restore a serialized committed checkpoint into a fresh network and
  require deterministic nonlinear solve and publication replay.

The strict Serial/OpenMP workflow records the 1D and pinned 0D commits,
source hashes and verbose CTest output. The fixture prints per-case
residual, root comparison, inventory and solver iteration summaries.
The full native CI also includes this CTest when the experimental 0D
residual-network header is available.

## Initial strict native receipt

GNU C++/Fortran 14.2, yaml-cpp 0.8 and FFTW 3.3.10, with the numerical
0D source pinned to `bb85be415e600546023fa84f29c523e1dbc1fe3d`.
The Serial native run passed all eight fixtures: 24 accepted steps,
120 primary solves, 24 serialized replay solves and 72 candidate-rejection
checks. The primary solves performed 240 Newton iterations and 846 GMRES
iterations in total; these are workload observations, not performance gates.

| Quantity | Observed maximum | Acceptance gate |
|---|---:|---:|
| Actual scaled residual | 1.67108549221e-13 | 1e-10 |
| Scaled root difference from cell Jacobi | 6.77626357803e-16 | 2e-8 |
| Independent total-volume defect | 2.56045185054e-15 mL | 1e-7 mL |
| External-ledger change | 0 mL | 1e-12 mL |

Each case retained six or eight nonzero endpoint rows. CI checks on the
uploaded commit supply the Serial/OpenMP integration receipts; see the
associated pull request for those run links and the exact qualified head.

## Limits

This is a short synthetic transaction qualification. One cell per vessel
avoids claiming differentiability of multi-cell MC reconstruction at
limiter switching surfaces. Passing these fixtures does not establish
long-period convergence, time or mesh refinement, super-CFL stability,
valve switching, stateful stenosis, viscoelasticity, physiological
accuracy, or a speedup. The larger branching benchmarks remain frozen
linear qualifications; their results are not nonlinear trajectory evidence.
