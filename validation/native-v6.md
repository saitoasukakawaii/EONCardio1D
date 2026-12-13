# Native v6 qualification: RK4 dynamic heart and phase-matched convergence

## Implementation

`Cardio0DRK4Bridge` binds every upstream prescribed-pressure node to exactly one external 1D port. Upstream EONCardio0D is pinned to `01d285332ca03dda19558f3aeb7b230e3ce13f57`; no production 0D sources are copied or changed. Pressure is held constant over a macro-window on both sides. The nonlinear residual is the difference in the actual integrated 1D outward and RK-stage-weighted 0D inward volumes, divided by the macro-step. The same signed volume exchange and static pressure work are audited before non-throwing prepared commits. Substep counts are computed without spurious roundoff-sized terminal substeps. This coupling is piecewise constant and is not fourth-order despite RK4 inside 0D.

`CycleMonitor` stores a single phase-sampled cycle, reports the maximum channel-normalized phase-matched waveform difference, and requires consecutive passes. `committedFields()` exposes copies of all 1D physical cell areas, flows and viscoelastic history; it rejects sampling an uncommitted trial.

## Tests and provenance

- Actual upstream RK4 kernel, linear two-port R-C analytical discrete solution: 40 macro-windows, stage-integrated signed flow, volume, deterministic replay, rollback, equal subdivision and invalid binding rejection.
- Native synthetic distributed circuit: actual Mynard four-chamber and four dynamic-valve laws (heart parameters from the pinned `examples/mynard.yaml`); synthetic arterial, venous and peripheral loads. This is a coupling benchmark, **not a reproduction of the published full physiological network**.
- Exact local FFTW 3.3.11, yaml-cpp 0.8.0 and Eigen 3.4.0. Numerical-only 0D build uses the original upstream network/RK4/Mynard/coronary files. GNU C++/Fortran 14.2.0, strict floating point. Remote CI also exercises the normal full 0D library with distribution-provided compatible dependencies.
- Three macro-step caps 0.2, 0.1, 0.05 ms, each one beat. See `native-v6-rk4-audit.json`; independent Python reads only exported CSV and reconstructs per-port exchanges, static work and volume balance. The ratio of maximum-channel L2 differences is about 1.92–1.99, consistent with first-order coupling; this is not a formal order proof or spatial refinement.
- Long run: 20 cycles (16 s), 80591 macro-steps, 400591 RK4 substeps, zero rejected attempts. Forty phase samples per cycle, all 1D A/Q and viscoelastic histories if present, 0D p/v/q/motion/ppc; floors are documented in the test driver. Tolerance 1e-3, min 3 cycles, 2 consecutive passes. Cycles 19 and 20 pass (errors 9.81861e-4 and 7.10907e-4). Solver-reported maximum volume drift 8.37871e-16 m3. Raw long-run log: `native-v6-periodic.txt`. Independent CSV audit covers the three first-beat refinements, not the full 20-beat trajectory.

## Reproduction

After building with pinned native dependencies (v5 instructions), run:

```sh
build/coupling-rk4-bridge-check
build/coupling-rk4-closed-loop-check --cycles 1 --dt 0.0002 --csv coarse.csv
build/coupling-rk4-closed-loop-check --cycles 1 --dt 0.0001 --csv fine.csv
build/coupling-rk4-closed-loop-check --cycles 1 --dt 0.00005 --csv finer.csv
python3 tests/audit_rk4_closed_loop.py coarse.csv fine.csv finer.csv
build/coupling-rk4-closed-loop-check --cycles 20 --dt 0.0002 --require-periodic
```

The long run exits 2 if the requested phase convergence is not reached, and 1 for numerical/configuration errors. It is not an automatic short CI test. Native large-network scalability, independent full-period trajectory audit, published network reconstruction and 3D/FSI coupling remain separate qualification tasks.
