# MONO-09g: reproducible frozen monolithic PC comparison

This is a benchmark and numerical gate for the four existing experimental
preconditioners, not a new physical solver or an assertion of speedup.
Each fixture builds the real native 1D network and pinned EONCardio0D
residual model, with five cells per vessel and a smooth nonuniform MC
base. All four preconditioners see exactly the same analytic frozen JVP,
manufactured physical correction d*, RHS J*d*, row scaling and GMRES
options (restart 40, limit 480, relative tolerance 1e-9). The reference
direction is nonzero in every scale family. The 0D differential row
scales in this benchmark are characteristic state/dt; the production
nonlinear solver's existing scaling is not modified.

## Measurements and gates

The initial RHS JVP warms the native base outside the timer. Record setup
time, GMRES plus final physical inverse recovery time, accumulated inverse
time, accumulated JVP time, GMRES iterations and inverse/JVP call counts.
One post-solve JVP checks the true scaled relative L2 residual <= 2e-9;
independently check the scaled relative L2 solution error <= 5e-6.
These two audits are excluded from timing and do not trust a solver
recurrence residual. Any exception or failed gate fails the run. Rows
already written remain in the CSV. Accepted-state checkpoint must not
change. Timings are descriptive, never CI pass/fail thresholds.

Smoke: 2 and 8 serially connected vessels, dt / committed explicit CFL
limit 0.5 and 2, four PCs, one repeat = 16 CSV rows per build mode.
Extended (manual, exploratory): 2/8/32/64 vessels, ratios .5/2/4/8,
three repeats with rotated PC order = 192 rows if all cases converge.
The 64-vessel chain stays within the existing 256 endpoint-row budget.
No claim of stable nonlinear time stepping at those ratios. These are
linear solves, not BE time-accuracy or physiological validation cases.
If an extended solve fails, retain partial output, investigate, and do
not average only surviving configurations or loosen the numerical gate.

Build with a compatible pinned 0D source, then run:
```sh
cmake --build build --target native-monolithic-pc-benchmark --parallel 2
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE ./build/native-monolithic-pc-benchmark --smoke smoke.csv
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE ./build/native-monolithic-pc-benchmark --extended extended.csv
```
The dedicated workflow saves CSV, source hashes, exact 1D/0D revisions,
compiler/CPU and OpenMP context. It uses only official Ubuntu package
sources to avoid unrelated Microsoft package-server HTTP 403 failures.
Use repeated timings on the same dedicated machine for performance
conclusions; shared runners and a single smoke sample are noisy.

## Executed local qualification

GCC 14.2 strict C++20 O2, -Wall -Wextra -Werror, -fno-fast-math,
-ffp-contract=off and a separate O1 ASan/UBSan build both passed
60 independent dense reference cases, 10 rejection cases, exact call
accounting, and independent residual/solution gates. Max scaled relative
solution error 1.27629616335e-13 and residual error 1.27614495228e-13.
Exact tested blobs:
FrozenLinearBenchmark.hpp b01c782aedc260621d30ad762dfeb5990fef7ce8;
frozen_linear_benchmark.cpp 6e3168a170d839fdac1b767115beb8263db9e770;
CoupledSchur.hpp 84db74c2379d2db91c2e437fbed1e4459b47c251.
Native benchmark compile/execution is pending; the local container lacks
yaml-cpp/FFTW development headers. No timing measurements, native
convergence or performance claims are inferred from the standalone test.
