# JUNCTION-04: native stenosis network qualification

This is a manufactured two-vessel transient, not a paper reproduction or
a clinical validation. It depends on the quadratic loss correction in
the JUNCTION-02/03 branch. No production solver code is changed here.

## Scope and predeclared gates

Two uniform arterial vessels (each 0.03 m long and 0.003 m in radius)
use the native wall law, reconstruction, node dispatch and finite-volume
update. Use 12 and 24 cells per vessel, 50% and 80% area stenosis, two
cycles of a signed 400 Pa, 5 Hz pressure input, and a resting 80% control.
The distal boundary uses the production zero-reflection condition.
The serial and checked OpenMP execution lanes are separately audited.

The raw face states and vessel inventories are checked independently by
a Python program. It reconstructs the configured SI loss coefficients
from the geometry and material constants, the wall pressure from area,
and the total-head drop including linear, quadratic and inertial terms.
It verifies positivity, finite state, CFL, history continuity, step and
cumulative mass, forward and reverse flow, dissipative work, and that
the quadratic term is actually exercised.

Predeclared gates: junction flow mismatch < 1e-14 m3/s; wall pressure
error < 2e-6 Pa; pressure-drop error < 2e-6 Pa plus 2e-10 times
the absolute expected drop; per-vessel per-step volume balance error
< 2e-17 m3; cumulative two-vessel volume error < 2e-15 m3.
These are numerical consistency tests, not spatial convergence-order
or physiological accuracy gates.

## Reproduce

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DHREATS_BUILD_TESTS=ON -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF -DUSE_OpenMP=OFF
    cmake --build build --target stenosis-network-check --parallel 2
    python3 tests/audit_stenosis_network.py --self-test
    build/stenosis-network-check receipt.csv serial
    python3 tests/audit_stenosis_network.py receipt.csv audit.json

For the OpenMP lane configure with USE_OpenMP=ON and set
OMP_NUM_THREADS=2 and OMP_DYNAMIC=FALSE; use the parallel argument.

The standalone audit self-test passed locally: one algebraic positive
control and six rejected mutated records. The tested Python blob is
a48061ae76a4b95678a7959c5e8cecf30c0693fc. Full native compilation and
trajectory validation remain pending CI. The local environment lacks
the complete checkout and development dependencies.

The current CoupledNetwork API deliberately rejects dynamic stenosis.
This test exercises the native VesselPlan path only and does not
qualify stenosis in transactional 0D–1D coupling or LTS. Do not rerun
unaffected prior literature trajectories for this test-only increment.
