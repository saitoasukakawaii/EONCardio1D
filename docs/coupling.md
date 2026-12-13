# EONCardio1D external coupling v1

Historical v1 contract; see [coupling-v2.md](coupling-v2.md) for new macro-step APIs and verification limits.

The original HEART-TFBLAB solver is retained. The new adapter drives its real
MUSCL–Hancock reconstruction, junction solves, boundary fluxes and Euler
update; it is not a second surrogate solver. No EONCardio0D code is copied.

## Build and link

On Ubuntu 24.04, install `g++ gfortran cmake pkg-config libeigen3-dev
libyaml-cpp-dev libfftw3-dev`, then run:

```sh
cmake -S . -B build -DHREATS_BUILD_TESTS=ON -DHREATS_NATIVE=OFF -DHREATS_STRICT_FP=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

An embedding application can `add_subdirectory(EONCardio1D)` and link the
`EON::Cardio1D` target. The original CLI binary name `HREATS-TFBLAB` is unchanged.
The embedding application requires C++20. The new adapter does not create
output files or automatically advance the cardiac cycle.

## Contract

Mark each terminal inlet `inlet: external` and each terminal outlet
`outletType: external` in the existing YAML. The current adapter requires all
terminal nodes to be external. The node ID is the existing 1-based `sn` or
`tn`, not an index in a user-supplied command array. Internal bifurcations,
trifurcations, merges and conjunctions are still handled by the native solver.

```cpp
#include <eoncardio1d/CoupledNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <array>
using namespace eon::cardio1d;

int main() {
    CoupledNetwork net(YAML::LoadFile("examples/coupling/elastic_network.yaml"));
    const double dt = 0.4 * net.maxDt();
    const std::array commands{
        PortCommand{1, Control::outflow, -1e-7},
        PortCommand{2, Control::pressure, 10000.}
    };
    auto trial = net.trialStep(dt, commands);
    // Use trial.ports and trial.volumeResidual in an external coupling solver.
    net.commit(); // only after accepting all coupled domains
}
```

| Quantity | Unit / convention |
| --- | --- |
| Pressure | Pa, absolute luminal pressure in the solver's pressure reference |
| Area | m² |
| Outflow | m³/s, positive out of the 1D domain at either end |
| Volume | m³ |
| Time | s |

At the inlet, axial flow equals minus outward flow; at the outlet they are
identical. If the 0D convention is also outward, its port flow is the negative
of the corresponding 1D port flow. Convert Pa/mmHg and m³/s/mL/s explicitly
using the helpers in `Port.hpp`. Match pressure references between models.

At an elastic subcritical terminal, the outward characteristic is
`w = u_out + I(A)`, where `I'(A)=c(A)/A`. Pressure control inverts the actual
native wall law, and flow control solves `Q_out/A + I(A) - w = 0` on the local
subcritical branch by damped Newton in log-area. The boundary pressure is
static pressure. This must not be confused with the total-pressure condition
used by the existing internal junctions. The local tangent is

`dP/dQ_out = -rho*c^2 / (A*(c-u_out))`.

It holds for a fixed reconstructed interior state and is not a general
multiport or multistep Jacobian. Strong coupling across subcycling or implicit
interior steps must include the actual network response.

The returned `PortResult::fluxState` is the state used by the native
finite-volume face flux (MUSCL–Hancock predictor), not a measurement of the
cell-centre pressure at the new time. The command is held constant for the
whole step; `dt * outflow` is the exact corresponding boundary volume
transfer in the discrete mass equation. For a matched 0D step the integrator
must use that same integrated volume, with the opposite sign. Matching
an end-of-step 0D pressure to this face pressure gives a mixed time
staggering; this v1 makes no second-order coupled-time accuracy claim.

`trialStep` first restores any previous uncommitted trial; the accepted state
never advances on a failed trial. `commit` advances accepted time and volume.
`rollback` discards the trial. The accepted CFL estimate is returned by
`maxDt()`; external face CFL and reconstructed-state checks can require
reducing the step. The adapter stores the mutable vessel arrays and flux
states; no raw span is rebound. The v1 trial driver is serial so a thrown
exception can propagate out of the existing junction solver to rollback.
It is not an MPI or distributed checkpoint implementation. Fatal process
exits in the legacy program are not recoverable by a C++ exception handler.

For an all-external-terminal network the reported discrete volume residual is
`V_after - V_before + dt*sum(Q_out)`. It is a diagnostic rather than a
silently applied correction or a claim that every junction converges.

## Scope / next steps

- Supported by design: elastic arteries and veins (including the existing
  venous collapse law), external subcritical pressure/flow commands,
  unchanged internal junction equations, accepted-state transactions.
- Intentionally rejected in the current adapter: legacy internal heart,
  Windkessel and structure-tree terminal histories (represent these in the
  external 0D network); dynamic stenosis, pressurization, viscoelastic wall
  state, transport, and ADIOS2. Legacy standalone CLI modes remain available.
- `tests/coupling_network.cpp` includes a small independent implicit RCR
  load driver to exercise the interface when all native dependencies are
  present. It is not a completed EONCardio0D coupled validation.
- Next: run all integration tests and targeted legacy regression; add
  EONCardio0D dynamic flow-injection ports, a shared-step coordinator and a
  closed-loop mass-balance benchmark. Then extend snapshots for history-bearing
  models, general multiport derivatives, subcycling and parallel execution.

## GUI native field sampling

`committedFields()` additionally exports native cell centers `positionM` and `staticPressurePa` from the actual arterial/venous wall law evaluated on committed cell area. Viscoelastic pressure is intentionally omitted until a full committed-history diagnostic is qualified. No pressure is reconstructed from interpolated endpoint values. The existing balanced taper test checks native reference pressure and spatial ordering; runtime qualification is pending CI.
