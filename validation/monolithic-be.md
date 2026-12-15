# MONO-08–11 experimental monolithic BE path

Depends on MONO-05–07 (#35); its original CI head remains unchanged.
MONO-08: scaled analytic-JVP Newton/GMRES with a fixed right inverse per
Newton step, actual residual line search, no finite-difference substitution.
A nonsmooth 1D branch fails closed; smooth 0D qualification is explicit.
MONO-09 initially provided cell-local 2x2 block Jacobi using first-order
frozen wave speed and momentum friction, plus a small dense 0D diagonal
block. Subsequent increments cache the 0D LU and add optional
[vessel tridiagonal](mono-vessel-block-pc.md),
[coupled Schur](mono-coupled-schur.md),
[junction correction](mono-junction-correction.md) and
[sparse endpoint](mono-sparse-endpoint.md) preconditioners, with
[packed immutable factors](mono-packed-endpoint.md).
MONO-10: experimental EONCardio0D ResidualNetwork storage coupling.
1D uses SI A,Q, p; 0D uses mmHg, mL, seconds. A port's outward flux enters
the 0D volume balance as a negative residual term, Q_out*1e6. It does
not enter the 0D external ledger. Pressure commands convert mmHg to Pa.
JVP includes both pressure-to-flow and cell-to-storage feedback terms.
Every external port must bind to a storage node, no pressure reservoirs,
valve active-set changes, viscoelasticity or stateful stenosis support.
The candidate solve is read-only. Acceptance rechecks the complete
residual and total-volume ledger, verifies the previous checkpoint,
prepares the 1D BE trial on owned scratch, then commits 1D and swaps
the accepted 0D vector with no throwing operations between publications.
This is the experimental ResidualNetwork API, not legacy Network stepping.

MONO-11 initial qualification targets: standalone analytic Newton and local
block inverse; pinned upstream 0D header + actual native 1D one-cell
storage loop, JVP vs finite difference, conservation, failed accept,
joint commit and checkpoint replay. Strict Serial/OpenMP CI captures
source hashes, 0D commit and logs. The existing one-vessel native check
passed in [PR #44](https://github.com/saitoasukakawaii/EONCardio1D/pull/44),
including its Serial/OpenMP full native CI. The follow-up
[short nonlinear multi-junction qualification](monolithic-junction.md)
adds internal junctions and repeated joint transactions. Smooth initial
fixtures do not establish general nonsmooth convergence, large-network
performance, super-CFL stability, temporal order, or clinical validity.
Further native multi-vessel/resistance/stenosis, time and mesh refinement,
long periodic and performance qualification remain mandatory.
No claim of production readiness. No unrelated previously qualified
long trajectory is rerun by the targeted workflow.
