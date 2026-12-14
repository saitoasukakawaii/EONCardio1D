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
The fresh-context implementation is a correctness reference, not an HPC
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

## MONO-02: reusable residual evaluation workspace

`makeCellResidualEvaluator()` builds an owned native clone once from a
supported accepted configuration. Reuse its layout, native reconstruction
and Euler work buffers, port ordering, and inactive output buffers.
`evaluateInto(candidate, commands, output)` evaluates the same reduced
spatial operator as MONO-01, publishes the output only after all physical
and conservation audits pass, and preserves the caller's output on any
exception. Reusing a persistent output allows both vector buffers to
alternate after their first allocation. The convenience `evaluate()`
returns an owning result; the original `evaluateCellRhs()` retains
fresh-context behavior.

Every call replaces every candidate cell and poisons the previous face
states before reconstruction. Stateless node roots are initialized from
the newly reconstructed values; both published endpoints are audited
before RHS assembly. No accepted state is evolved. The workspace can
outlive its source network, and does not read the source's later trial or
accepted fields. The scope is unchanged: elastic stateless networks,
pressure/flow ports, conservative interior-junction opt-in. One workspace
per concurrent caller; the same context is not reentrant. A reusable
workspace is not a claim that all lower-level operations are allocation
free or that the overall nonlinear solve is production-ready.

The new native regression tests alternate two nonuniform candidates and
mixed pressure/flow commands, compare repeated and interleaved contexts
bitwise with freshly constructed reference contexts, check reuse of the
two output buffers, exercise invalid commands and failures after partial
scratch updates, verify alias-safe input/output, ensure a failed probe
preserves the last accepted output, and verify source lifetime/trial
isolation. Run it via the targeted workspace CI or CTest.
Full native execution of these additional tests is pending CI; the
existing locally qualified MONO-01 layout helper is unchanged. No
performance number or end-to-end native acceptance is claimed yet.
