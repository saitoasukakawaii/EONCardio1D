# v7 waveform coupling and Newton–Krylov qualification

Base: merged native v6 (`2515d1f1d9487499c12ac8f14ae8bebbd9868ba6`). Local numerical-kernel build: GCC/GFortran 14.2, strict FP, FFTW 3.3.11, yaml-cpp 0.8.0, Eigen 3.4.0, pinned EONCardio0D `01d285332ca03dda19558f3aeb7b230e3ce13f57`.

## COUPLE1D-16/17: affine interface waveform

An opt-in macro-window pressure `p(s)=center+amplitude*s`, `s=2(t-t0)/dt-1`, uses one common, fixed midpoint subgrid for the two numerical domains. Each side integrates actual flux (`qmean` for RK4). Newton matches both `sum(dV)` and `sum(s*dV)` for each port; pressure work is independently reconstructed as `center*sum(dV)+amplitude*sum(s*dV)`. The grid is fixed for all trials in a window, the whole window is rolled back after a rejected substep, and the constant-pressure solver remains available. Do not interpret the last sampled 0D prescribed pressure as the polynomial endpoint. This implementation freezes pressure during each shared substep; it is not an arbitrary independent-grid higher-order time integrator or exact stage-varying RK4 forcing.

- Forced smooth RC continuous solution: errors 4.64531e-4, 1.16130e-4, 2.90323e-5 mmHg at 0.1, 0.05, 0.025 s; ratios 4.0001 and 4.00002.
- Smooth closed two-reservoir system (both sides use the actual upstream RK4 numerical kernel, not a native 1D tube): errors 5.84258e-8, 3.60433e-9, 2.23821e-10 mmHg. The fixed-mean-pressure symmetry makes this special reference favorable; it does not establish general fourth-order coupling.
- Synthetic native artery + vein + Mynard heart: complete 0.8 s for 0.2, 0.1, 0.05 ms macro caps (4030, 8035, 16037 macrosteps). The independent audit checks all raw rows, actual reconstructed pressure at common phase times, two flux moments, storage and work. No rejected macrosteps. Max system drift 4.291e-16 m3, flux mismatch 6.389e-18 m3, moment mismatch 1.526e-18 m3, static work mismatch 6.159e-14 J. Raw CSV digests in native-v7-krylov.json.
- Native refinement differences decrease, but observed ratios range approximately 1.19–5.64 by output. The 0D time limit and 1D CFL also change the common subgrid. Do not claim general second order for the native network. Isolate spatial/boundary truncation error and independently varying subgrids before closing 16/17. No published physiology validation is claimed.

## COUPLE1D-18/19/20: matrix-free interface Newton

Optional right-preconditioned restarted GMRES, twice-modified Gram–Schmidt, true residual check, feasible directional finite differences, scaled nonlinear line search and final conservative trial replay. The local analytic 1D characteristic impedance is an approximate inverse diagonal only; off-diagonal 0D and 1D state response remains in directional residual evaluations. Dense Newton is the default reference. The matrix-free basis requires O(n*restart) vector storage plus the small projected matrix.

- 256-unknown nonsymmetric nonlinear surrogate: scaled residual 1.49833e-12, 41 residual evaluations, 12 GMRES iterations.
- Four-port native 0.04 s: dense 7638 vs Krylov 4030 residual evaluations; identical accepted time/substep grids; max pressure-center difference 2.270e-7 Pa, max chamber pressure difference 4.744e-11 mmHg. No rejected steps.
- Native scalability synthetic 16/32/64 parallel 1D tubes connected to two shared 0D compliant reservoirs, 32/64/128 ports, 64/128/256 waveform unknowns, 3 macrosteps each. Dense vs Krylov residual evaluations: 656/76, 1296/82, 2576/90. The final state agreement uses a near-zero floor; max scaled differences < 1e-3. Timings are single local runs, not a representative clinical network or an OpenMP scaling study. Production Jacobian differentiation and physiological large-network validation are still open.
- New serial and OpenMP regression tests cover waveform/bridge, native waveform, synthetic 256-dimensional Krylov, native Krylov and multiport comparison. Prior v6 numerical evidence retained. Fault injection rejects inconsistent moments/work and leaves both sides uncommitted.

Commands: build with the existing full CMake configuration, run `coupling-rk4-closed-loop-check --waveform --dt 0.0002 --cycles 1 --csv run.csv` (or `--krylov`); run `coupling-many-ports-check --tubes 64`. Audit three complete first-cycle waveform CSVs with `python3 tests/audit_waveform.py coarse.csv medium.csv fine.csv`. Raw CSV/log evidence is archived separately.
