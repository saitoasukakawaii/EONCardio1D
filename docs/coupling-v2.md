# COUPLE1D-06–15: implementation and qualification status

This is a development candidate, NOT an integrated validation release. The
original archive has a distinct immutable Git import commit. Preserve old
case receipts; run only regressions affected by changes in the coupling path.

| Stage | Delivered | Evidence/status |
|---|---|---|
| 06 | Explicit offline dependency failure, native OpenMP ON/OFF CI | Full configuration blocked locally; CTest port-only passed |
| 07 | `Multiport.hpp`, scaled pivoted dense solve, central-difference multiport response, damped Newton; `CoupledNetwork::flowResponse` | Independent affine/nonlinear test passed; native response not run |
| 08 | Snapshot/restore `visco->previousArea` | Experimental opt-in; native rollback tests authored, not run; full visco traction coupling not implemented |
| 09 | `trialWindow`, adaptive CFL substeps, whole-window rollback and per-port integrated flux/pressure work | Native tests authored, not run |
| 10 | Optional checked OpenMP reconstruction/Euler stages, serial boundary solves, rethrow after team; comparison test | Not built or benchmarked with native dependencies |
| 11 | `Cardio0DBridge.hpp`, closed backward-Euler junction mapping via current API | Syntax checked against byte-identical upstream header; not linked or run |
| 12 | Four-chamber synthetic closed-loop driver with two 1D regions | Authored, not run; no physiological or literature qualification |
| 13 | Arterial and venous standalone ports, mixed closed-loop driver | Port tests passed, coupled tests not run |
| 14 | Source registry and validation gate below | No new literature replay run |
| 15 | Dimension-neutral `Exchange.hpp`, common window and paired signs/work diagnostics | Independent exchange test passed; no real 3D or FSI coupling |

## Build gates

```sh
# Dependency-free numerical interface tests
cmake -S . -B build-port -DEONCARDIO1D_PORT_TESTS_ONLY=ON
cmake --build build-port --parallel
ctest --test-dir build-port --output-on-failure

# Full native tests on Ubuntu 24.04 (install dependencies if absent)
sudo apt-get install g++ gfortran cmake pkg-config libeigen3-dev libyaml-cpp-dev libfftw3-dev libjsoncpp-dev
cmake -S . -B build-native -DHREATS_BUILD_TESTS=ON -DHREATS_NATIVE=OFF \
  -DHREATS_STRICT_FP=ON -DUSE_OpenMP=ON -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF
cmake --build build-native --parallel
ctest --test-dir build-native --output-on-failure

# Optional full 0D–1D link: use the pinned upstream checkout
# https://github.com/saitoasukakawaii/EONCardio0D/commit/01d285332ca03dda19558f3aeb7b230e3ce13f57
cmake -S . -B build-closed -DHREATS_BUILD_TESTS=ON -DHREATS_NATIVE=OFF \
  -DHREATS_STRICT_FP=ON -DUSE_OpenMP=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF \
  -DEONCARDIO0D_SOURCE_DIR=/absolute/path/to/EONCardio0D -DBUILD_TESTING=OFF
cmake --build build-closed --target coupling-closed-loop-check --parallel
ctest --test-dir build-closed -R '^coupling-closed-loop$' --output-on-failure
```

## Macro-step and interface semantics

`trialWindow(H, commands, cflFraction, maxSubsteps)` holds the port command
constant in the macro-window and recomputes the CFL bound after each
substep. `trialStep()` retains its one-step API. Both always restart from
the accepted state; a failed substep rolls back the entire macro-window.
No implicit retry with silently altered time window is made. `PortResult`
records the last numerical face state, integrated outward volume,
time-mean static pressure, and integrated static pressure work. The
`StepResult::exchange(k)` function exposes the dimension-neutral contract.

`flowResponse()` applies central differences to the actual macro response
from the same committed state, then discards all trials. Adaptive substep
counts can change under perturbation; derivatives are numerical, not a
smooth analytic tangent at CFL switches. Re-evaluate the converged
candidate before committing. The generic dense solver is appropriate for
small interface systems; large port counts need matrix-free or sparse
methods and a cost/accuracy study.

The opt-in solver keys `couplingElasticViscoPorts: true` and
`couplingParallel: true` activate experimental visco history and checked
parallel vessel phases. Visco coupling uses the existing elastic face
characteristic plus the native split interior momentum diffusion. It does
NOT implement a consistent viscous traction boundary or viscoelastic total
pressure condition. Dynamic stenosis, legacy internal cardiac/terminal
history, transport and ADIOS2 remain rejected by the transactional adapter.
No process exit is recoverable. Do not enable experimental paths in a
production study before native regression and temporal convergence.

## 0D compatibility bridge

The upstream 0D interface at the pinned commit uses mmHg/mL/s,
`Network::step(t_new,h,previous)` and `Node::qsource` only on no-storage
Junction nodes. The bridge binds each 1D external terminal to a unique
junction. Positive 1D outward flow injects into 0D; convert with 1e6 mL/m³.
The existing 0D Network is rebuilt with the commanded sources for each
trial; the accepted state is not reinitialized. This is a compatibility
implementation, not the final efficient dynamic-port API. Closed-loop
mode rejects prescribed pressures, baseline external sources, RK4 and
unsupported junction branches; upstream constructor checks enforce the
latter. Dynamic Mynard heart/valve coupling requires future 0D changes.

The Newton unknown is constant port flux; residual is 1D time-average
static face pressure minus 0D BE end pressure. Integrated flux transfer
matches exactly up to roundoff. The mixed quadrature provides at most a
first-order coupling accuracy claim; a temporal refinement study is still
required. Pressure work is a diagnostic, not a total-energy balance.
A future 3D/ALE adapter needs relative mass flux, traction/work mapping,
pressure reference, area or flow-weighted projections and its own
checkpoint/restart. No 3D backend is linked in this revision.

## Literature qualification gate (not run)

* Boileau et al. (2015), doi:10.1002/cnm.2732; six 1D benchmarks, public
  supporting dataset doi:10.6084/m9.figshare.1586944. Use the provided
  reference inputs and waveforms, keep hashes and independent comparison.
* Mynard & Smolich (2015), doi:10.1007/s10439-015-1313-8, corrigendum
  doi:10.1007/s10439-016-1564-z. Whole-circulation benchmark: do not label
  the synthetic test a reproduction; the RK4 heart port API is still
  a prerequisite for matching the published model.
* Spilimbergo, Toro & Müller (2021), doi:10.4208/cicp.OA-2020-0132; use
  the original venous constitutive-law baseline before extending
  network-level collapsible venous validation.

Proposed acceptance (not literature-specified tolerances): paired flux
balance on every interface; report absolute and normalized total-volume
error and per-port pressure/work residual; three temporal refinements;
compare pressure/flow/area waveforms against original data with documented
units and phase; distinguish exact parameter reproduction from fitted
models. Reuse existing verified cases unless affected by a change.

## Local receipt

GCC C++20 port-only Release CTest: 4/4 PASS (port, vein, multiport,
exchange). New standalone tests pass `-Wall -Wextra -Wpedantic -Werror`.
`Cardio0DBridge.hpp` passes syntax-only compilation against exact upstream
`cardio.hpp` blob `cb90ff5f59636e5b24b6c4bf655a12504157eca8`.
Native CMake configuration is blocked by missing Eigen3 package config,
yaml-cpp and FFTW3 development package (the environment has an unrelated
Eigen header copy and FFTW runtime libraries, not a complete toolchain).
No full native build, network rollback integration, closed-loop run,
OpenMP performance measurement or literature replay has been completed.
