# MONO-01: native cell spatial residual foundation

For an elastic network with stateless algebraic junctions, expose a stable
per-vessel cell ordering [A_0,...,A_(M-1),Q_0,...,Q_(M-1)] in SI units.
`evaluateCellRhs` accepts arbitrary finite positive, subcritical cell
states plus one pressure or outward-flow command per external port. It
uses a fresh isolated clone, production MUSCL reconstruction at predictor
dt=0, the existing native node solve and conservative refinement, and
the actual native Artery::RHS HLL flux/source assembly at dt=0. No Euler
update, finite-difference time-advance map, or publication occurs.
The returned port samples are in the same order as ports().

The weighted continuity audit is sum(dx*dA/dt)+sum(port outward Q).
Its gate is 1e-15 m3/s + 1e-10 times the absolute-term scale.
A separate helper assembles the cell backward-Euler equation
R = U_candidate - U_previous - dt*L(U_candidate).
The residual contains only cell variables; algebraic nodes/ports are
eliminated by their native characteristic equations. It is not yet a
monolithic 0D–1D system or a complete Jacobian.

Scope: elastic stateless networks; pressure/flow ports; no transport,
ADIOS2, viscoelastic, valves or stateful stenosis. Networks containing
ordinary/resistive interior junctions must explicitly enable
couplingConservativeJunctions. Nonfinite, nonpositive or supercritical
states fail closed; a pending trial is rejected without destroying it.
The clone-based implementation is a correctness reference, not an HPC
allocation-free implementation, and dt=0 spatial reconstruction has
nonsmooth limiter branches. No implicit time integrator, unconditional
stability, analytic JVP or global nonlinear convergence is claimed.

## Qualification

Standalone layout/residual test passed locally under strict C++20
Release and ASan+UBSan: deterministic offsets, signed flows, exact
manufactured backward-Euler residual, independent weighted volume
ledger, detected mass defect and 14 invalid-input rejections.
Tested Git blob identities:
- NetworkResidual.hpp: ca484194f197e805bd333475793f9e3e777ce124
- network_residual_layout.cpp: f9c3311288da73c0ef86ca774ae778b83dd8d015

The native CTest adds one- and two-vessel elastic cases, uniform
equilibrium, an independently predicted first-cell continuity flux,
arbitrary nonuniform candidate states, mass sum, repeatability,
manufactured BE residual, invalid states/commands, pending-trial
isolation and comparison with the first explicit step from rest.
Native test execution remains pending CI; local environment lacks
yaml-cpp and FFTW development headers and GitHub DNS. Do not claim the
native integration is qualified until these tests actually execute.

Next: reusable residual evaluation scratch context, consistent smooth
branch tangent/JVP and directional finite difference audits, then
coupled 0D residual assembly with a fixed SI scaling contract.
