# MONO-09c/d: cached 0D LU and coupled Schur preconditioner

Stacked on #37; the cell-Jacobi default remains selected. Its 0D block and
the vessel-tridiagonal option now reuse row-equilibrated, pivoted LU per
Newton iteration instead of factoring on every GMRES application. This
changes rounding, not the residual or stepping scheme.

The opt-in MonolithicPreconditioner::vesselSchur uses
S = D - C Atilde^-1 B, where Atilde is the existing vessel block
tridiagonal approximation, B and C are sparse physical-unit coupling
blocks, and D includes the direct 0D-pressure-to-port-flow feedback.
The exact full coupled JVP remains the Newton linear operator.
Pressure basis JVPs replace D's active columns and extract B. Endpoint
cell basis JVPs extract C (up to two cells per port under the existing
fixed-material reconstruction contract). This is a conservative stencil
superset. Shared storage/pressure bindings are deduplicated. Wider
reconstruction stencils or stateful ports would require revisiting this
support assumption. Smooth-branch checks are unchanged.

Only the active pressure columns require Atilde inverse applications
during Schur assembly. No dense 1D-by-0D cache is retained. Each Schur
apply uses two frozen vessel solves, sparse cross-block multiplies and
one cached small dense Schur solve. Setup still invokes the full native
JVP for each selected basis, so it is not a claim of measured acceleration.

## Executed local qualification
GCC 14.2 C++20 strict O2 (-fno-fast-math -ffp-contract=off -Wall -Wextra
-Werror) and a separate O1 AddressSanitizer/UndefinedBehaviorSanitizer
build (-fsanitize=address,undefined, detect_leaks=1) each passed:
180 pivoted and row-scaled LU solves, 300 manufactured Schur solves
(including zero B or C), 12 rejection tests. Repeated factor application
is deterministic, setup inverse counts and two solves per apply verified.
Maximum normalized LU solution error 1.29913090266e-15;
Schur solution error 1.65305978157e-15;
Schur operator residual error 1.65153232188e-15.
Exact local/remote tested Git blobs:
CoupledSchur.hpp 84db74c2379d2db91c2e437fbed1e4459b47c251;
coupled_schur.cpp f49cc923db6bd1f73b86c45b4ec16c03041b45dc.

Native strict Serial/OpenMP CI pending: actual 0D residual model and
native 1D, four five-cell sparse-block audits (legacy/MC, shared or
distinct storage), four RHS per configuration, full JVP block-equation
check, one-cell coupled same-root comparison for all three PC choices,
transaction checks. Local yaml-cpp/FFTW headers unavailable. No
native convergence, performance or production readiness claim. All
parent PR acceptance gates remain mandatory.
