# MONO-05/06/07: junction elimination and native network JVP prototype

Stacked on MONO-04b (#34); leave its CI head unchanged.

- MONO-05a: eliminate ordinary and fixed-resistance nodes using the common
  head direction. For each outward flow q, H=(p-R*q)/rho+u²/2,
  dH=(c+u)*dw-(c/A+R/rho)*dq. Enforce sum(dq)=0 by the weighted
  common head. This reuses actual converged samples; it does not
  differentiate the finite-tolerance native nonlinear iterations.
- MONO-05b: local BE stenosis derivative with explicit previous-flow
  direction and fixed timestep/loss coefficients, not in the stateless
  global operator. Stateful stenoses, valves, viscoelasticity, transport
  and ADIOS2 remain outside the supported network residual contract.
- MONO-06: evaluate the native primal spatial residual on owned scratch,
  reconstruct directions, eliminate native nodes/ports, assemble HLL
  and geometry/friction flux directions, and audit differentiated mass.
  All four external controls now accepted by the reference residual.
  No state advance; a false smooth flag is NOT a linear Krylov JVP.
  Discontinuous limiter branches and inconsistent native roots fail closed.
  Current implementation allocates per-call derivative scratch; no
  performance qualification or cached linearization claim.
- MONO-07: fixed-history backward-Euler residual direction v-dt*L'v.
  No accepted-state implicit step or time-order claim yet.

## Evidence

Independent Python/SciPy mathematical verification in the current turn:
252 manufactured directional cases, 2/3/4 faces, arterial/mixed venous
materials, ordinary/resistive nodes, reverse/zero/forward flow; independent
log-area quadrature and simultaneous nonlinear root on characteristic,
mass, head equations. Richardson centered differences h=1e-3 and h/2.
Maximum normalized direction error 7.88737975975e-09, mass direction
5.05230777264e-16, primal root residual 4.48245200793e-16.
This checks the formula, not compilation or C++ execution.

Native CI still required: 12 full network JVP comparisons on single
and two-vessel networks, arterial/venous, pressure/impedance/absorbing
and flow boundary commands, differentiated mass and checkpoint integrity.
Serial/OpenMP strict configurations; source hashes and logs retained.
Additional qualification needed for 3/4-way native nodes, nonzero node
resistances, local stenosis history directions, non-smooth branches,
large networks and performance. Do not merge until #33/#34 and new CI
pass, branch is aligned to main and independent review is complete.

MONO-08–11 remain open: analytic Newton–Krylov, block preconditioner,
coupled 0D residual and transactional commit, time/refinement/stability
and performance evidence. Do not claim production implicit solver.

Review follow-up: the full-network test now uses a non-quadratic
profile to avoid identical reconstructed interface states at an HLL
branch tie. Added 252 planned standalone junction directions and 18
local stenosis/previous-flow directions using production characteristic
solves and centered reference perturbations. These C++ tests remain pending.
