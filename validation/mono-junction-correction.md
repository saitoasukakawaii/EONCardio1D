# MONO-09e: experimental cross-vessel endpoint correction

The opt-in MonolithicPreconditioner::junctionSchur retains the existing
local pressure coupling B,C,D and replaces the frozen per-vessel inverse
T^-1 with (T+E)^-1. E includes only off-vessel BE Jacobian entries
from stateless internal conservative junctions, including resistance
and legacy endpoint stencil derivatives. No diagonal vessel term is
replaced, and E alone need not conserve mass: the full exact analytic
JVP and physical acceptance gates remain unchanged. Stateful nodes
are still unsupported. The shared local endpoint reconstruction retains
the native primal-match and nonsmooth guards of the pressure path.

With E=U V, U injecting distinct affected endpoint residual rows and
V the corresponding compact sparse rows, use
(T+UV)^-1 = T^-1 - T^-1 U (I+V T^-1 U)^-1 V T^-1.
The factor is frozen per Newton iteration. Setup needs one vessel
inverse per distinct affected row; each application needs two vessel
solves (one if there is no correction). It retains no dense full-network
Jacobian or N-by-rank response cache. Dense endpoint factor storage is
O(k^2) and factorization O(k^3). Default limit k<=256, explicitly reject
larger or singular corrections, no silent regularization. Large networks
need a scalable sparse/iterative endpoint solver in a later stage.
Existing cellJacobi remains default, vesselSchur remains available.

Local strict GCC 14.2 C++20 -O2 -fno-fast-math -ffp-contract=off
-Wall -Wextra -Werror and separate ASan/UBSan -O1 builds each passed
180 manufactured solutions and 12 invalid input rejections, rank-zero
path, repeated application, exact setup and inverse call counts.
Maximum relative solution error 5.37435283869e-16 and residual error
5.12877547563e-16. Exact tested Git blobs:
JunctionCorrection.hpp 5fb5e7cac53728167c8ba6f8306e23cdd71312c6;
junction_correction.cpp f3a9bdee6fd0787801fc67f2eb6baa14189c6554;
CoupledSchur.hpp 84db74c2379d2db91c2e437fbed1e4459b47c251.
These results qualify the standalone algebra, not native extraction.

Native CI pending: 12 smooth configurations, chain/bifurcation/
trifurcation/confluence, MC/legacy, venous and resistive chain;
96 full-JVP off-vessel probes, corrected inverse block equations,
checkpoint/replay; multi-vessel coupled Schur block audit and
zero-internal-node fourth-PC same-root/transaction test.
Native compilation unavailable locally (missing yaml-cpp/FFTW headers).
No measured speedup, large-network stability, or production claim.
