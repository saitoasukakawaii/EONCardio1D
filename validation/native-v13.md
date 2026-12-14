# COUPLE1D-20: conservative native local time stepping and CFL-aware mesh planning

Baseline: PR #8, main `ce75ed84eacad0c748fb12b10b956e4a4418c84e`, source tree `b25244e285bb2a117c6ffcb69bf638bbea0d6d23`. Native serial/OpenMP CI passed 34/34 tests each; both pinned EONCardioCoupling interoperability tests passed. Previously qualified trajectories remain unchanged.

## Experimental algorithm

`CoupledNetwork::committedCfl()` exports each accepted vessel's cell count and CFL limit including `Ccfl`. `trialLocalWindow()` chooses power-of-two local update counts from committed limits. All vessels synchronize at the macro-window endpoints. The MUSCL-Hancock predictor is recomputed only at the start of each vessel's local step and held over that interval. At each common microtick the native junction solve uses those local predictors; strict node mass refinement is mandatory. A register integrates the **actual axial mass and momentum numerical fluxes separately**; the local Euler corrector uses the integrated flux divided by its local step, rather than an averaged nonlinear face state. Local interior/face CFL checks, positive area, per-vessel volume and whole-window volume checks reject the candidate. No accepted state changes before commit. OpenMP reconstruction and update loops operate on disjoint vessel fields with per-worker scratch, exception capture and serial boundary/ledger processing.

The method is opt-in, first-order interface time approximation; no general stability or formal convergence order is established. Inactive predictors are frozen. Every junction is still solved on every microtick. Supported: elastic arterial/venous networks with existing stateless internal junctions and constant pressure, outward flow, or absorbing boundaries. Viscoelastic history and internal valves are rejected; transport, ADIOS2 and dynamic stenosis are outside this path.

`trialLocalLoadedWindow()` also supports one prescribed inward flow and ordered R/RCR terminal loads. It evolves copies of the load states at **each microtick** using the exact held-flow RCR response and the native affine impedance characteristic solve. Each outlet's independent endpoint storage change and distal volume are compared with the integrated outward volume. `advanceLoadedNetworkLocal()` publishes the final scalar load states together with the accepted 1D transaction. The macro inlet is held at its sampled midpoint; no arbitrary 0D or RK4 multirate coupling is claimed.

## Local qualification

Builds used the existing pinned FFTW 3.3.11, yaml-cpp 0.8.0, Eigen 3.4, GNU toolchain, strict FP, serial and OpenMP (two threads). New scheduler and flux-register tests, native LTS Y-network test, and related network/impedance regressions: 4/4 in each build; the OpenMP CTest invocation additionally included both large LTS first-cycle runs (6/6). Both Python CFL planner tests passed. Native tests cover unequal actual vessel step counts, same-window restart/replay, invalid boundary rejection and rollback, single-level equivalence, positive elastic arterial and collapsible venous fields, mixed R/RCR loads, and independent volume checks. On the Y networks, final relative L2 cell-flow differences versus the fine synchronous comparison decrease from 8.48247e-4 to 3.97532e-4 (artery) and from 2.42371e-3 to 1.26892e-3 (vein) when the macro step is halved. The forcing is sampled at each macro midpoint, so this is combined time/forcing sensitivity, not a formal convergence-order test. Over 200 loaded Y macrosteps, independent total inventory error 4.50656e-20 m3, maximum pressure residual 7.52698e-9 Pa, final flow difference 1.79601e-3 versus fine synchronous steps with the same held macro input. Local Y update work reductions about 17.5% compared with advancing every vessel on every shared microtick.

## Actual supplied large networks, one cycle each

Identical 4 mm target spatial grids, configuration, initial pressures and physical parameters as v11. The v11 CSVs are hash-verified and only their first cycle is used as synchronous comparison, not recomputed. The new driver uses `--balanced --strict-junction --direct-terminal --local-time 2`. All results below are from the actual C++/Fortran finite-volume kernels and microtick R/RCR response. The original supplied ADAN-labelled topology contains 77 segments.

| Case | Macro steps | Microticks | Cell updates | All-fast cell updates on same microgrid | Independent sampled inventory max (m3) | Worst first-cycle flow relative L2 |
|---|---:|---:|---:|---:|---:|---:|
| Matthys 37 | 2400 | 9600 | 6397945 | 12720000 | 1.54240e-17 | 0.173867% |
| ADAN 77 | 4031 | 15877 | 14449346 | 36263068 | 3.25599e-17 | 0.842434% |

Zero retries. Maximum terminal pressure residual 1.174e-8 Pa, maximum local vessel ledger residual 2.278e-21 m3. Each serial and two-thread trajectory has identical SHA-256 (see `native-v13-lts-audit.json`). Reductions 49.70%/60.15% concern the FV cell-update count against the same microgrid's all-fast strategy, **not** measured end-to-end acceleration, nor the old synchronous code's CFL step count. Microgrid and inlet time quadrature differ from v11. Neither long-run LTS periodicity nor 1 mm mesh convergence or author-data reproduction has been established.

## CFL-aware offline planner

`--cfl-profile CSV` records actual initial and minimum over committed phase-sampled CFL limits, not a continuous stability bound. `tests/plan_cfl_budget.py` reads these profiles with exact vessel labels/counts, ranks periodic v11 4 mm versus v12 2 mm waveform differences, and adds seeds and one-hop neighbors subject to predicted synchronous workload and minimum CFL constraints. The target uses the physical 2 mm count, so four-cell segments already at the target do not double needlessly. Estimated new local limits scale as `old_limit * old_cells/new_cells` with frozen characteristic speeds. Work estimates omit node solves and overhead. Proposed plans: 1422 cells (Matthys, one seed), 3068 cells (ADAN, ten seeds); sampled proxy bottlenecks unchanged (CeliacIi and thoracic_aorta_VI). See `validation/v13/` for profiles, exact plans, and full provenance/metrics. These new plans have NOT been simulated; their error and cost benefits are not established.

## Reproduction

Run the v11 benchmark driver at `0.004 1` with the additional `--local-time 2 --cfl-profile <case>-cfl.csv`. Retain `--initial-pressure 10000 --initial-load-pressure 10000` for ADAN. Save the trajectories as `<case>-lts.csv`, stdout/stderr as `<case>-lts.log`, and exit status as `<case>-lts.exit`. With the untouched v11 trajectory directory:

```sh
python tests/audit_lts_v13.py V11_DIR V13_DIR --parallel OMP_BUILD
python tests/test_cfl_budget.py
```

The audit recomputes inventory from the input geometry and stored pressures, verifies the original configuration/inlet/reference SHA-256, retains literal CSV column labels, checks work-count receipts and compares all phase-aligned P/Q/A and terminal channels. Full raw data and build logs are in the separate evidence archive.
