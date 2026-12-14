# MONO-09f: frozen native base reuse and local pressure columns

Stacked on #38. Public residual evaluation is unchanged apart from
invalidating the directional cache before any scratch mutation. Repeated
directional probes at bit-identical cell state and command order reuse
one successfully evaluated native base, including reconstruction and
node/port solves. The cache owns its key and primal output; one evaluator
per caller, nonreentrant. A changed bit, changed command, or public
primal call invalidates/rebuilds the base. Failed evaluation cannot
publish a new valid cache key. Per-vessel direction vector capacity and
outward direction scratch are reused, not a frozen derivative matrix.
The full analytic JVP and all existing audits remain in place.

The Schur path now derives pressure-to-RHS, pressure-to-outflow and
endpoint cell-to-outflow columns directly using the existing native
base, limiter/wall-law directions, and local pressure characteristic
root. Inlet and MC outlet slopes are fixed; legacy outlet uses only
the previous cell and the endpoint. The exact native face primal is
checked and reused. Non-smooth endpoint directions fail closed; global
non-smooth branches remain rejected by the full Krylov JVP. The
assembler accumulates shared-storage and shared-cell contributions
and converts mmHg/mL to SI explicitly. Setup uses no full-network
basis JVPs. The Schur approximate 1D inverse and default cell Jacobi
selection are unchanged; no speedup claim before native timing.

Local actual GCC 14.2 strict C++20 (-O2 -fno-fast-math
-ffp-contract=off -Wall -Wextra -Werror) and separate ASan/UBSan
builds passed 216 pressure block assembly cases, 6 rejection cases,
and the exact cache key/reuse/failure recovery audit (10 builds,
65 hits). Max normalized block-product discrepancy
5.87207425638e-15. Exact tested local/remote blobs:
DirectionalBaseCache.hpp 8fa6c68f111b19e6d8920477e306eff60f3c6562;
PressureCouplingColumns.hpp 7f6da68e0cdf2b8b350f93c697bba7fbdb15294e;
frozen_coupling_columns.cpp 062251dfdb9e7fbca9a7b12e65fa8a8afa2abd55;
CoupledSchur.hpp 84db74c2379d2db91c2e437fbed1e4459b47c251.
These are standalone cache and assembly tests, not execution of
the new native endpoint extraction.

Native CI pending: six 5-cell arterial, balanced-arterial and venous
MC/legacy configurations; compare local columns with full native JVP
for 24 directions; assert exact cache hits/invalidation and source
checkpoint integrity; inherited monolithic Schur block and same-root
checks. Native development dependencies are absent locally. Parent
PRs and native Serial/OpenMP gates are required before merge. No
stateful, viscoelastic or nonsmooth solver qualification is implied.
