# COUPLE1D-06–15 v3 qualification record

Original archive baseline: `6b209c4`. Previous complete local baseline: `6e477b82e2cadd73bf8e9661c3116ebfa515a650`.

Remote preview head at delivery: `f424907d5670fff372afc574f4af39bc477c92d5`. The remote main still contains only the original bootstrap README; the complete original archive has not been pushed. The preview holds the coupling headers, standalone tests, and exact gzip patches for the original native integration, adapter, native tests, example and CI. Those three patch blobs were verified against local git blob IDs. The bundle is preferred for full import. Do not treat the preview as a standalone complete physiological solver.

## Implementation

- 06: native integration CMake, offline dependency checks and CI preserved. Native configuration is blocked at missing Eigen3 3.4. yaml-cpp and FFTW development dependencies are also needed.
- 07: central finite differences with bounded perturbation shrinkage and feasible one-sided fallback; scaled multiport Newton. Standalone tests pass.
- 08: snapshots of vessel state, boundary values, characteristic speed and viscoelastic history; full-window rollback. Native test not run; viscoelastic boundary uses explicit elastic-interface opt-in.
- 09: characteristic-based area Newton for flow commands, internal and external face CFL checks and adaptive whole-window retry. Independent tests pass.
- 10: independent junction residual and physical-state checks; checked parallel update path. Native serial/OpenMP equivalence and performance not measured.
- 11: BE Junction Cardio0D bridge, SI conversion and generic transactional driver. Syntax check against the verified Cardio0D public header passed; real linked execution not run. RK4 is not supported by this bridge.
- 12: synthetic affine two-port closed-loop driver test with analytic oracle, conservation rejection and rollback checks passes. Native four-chamber closed-loop test remains unrun.
- 13: independent arterial/venous port tests including reverse flow pass. Actual mixed network simulation remains unrun.
- 14: no literature-scale rerun in this iteration. See earlier validation plan; not accepted as reproduced.
- 15: generic static hydraulic exchange and coupled step driver tests pass. No actual 3D/FSI adapter or FSI benchmark is validated.

## Test evidence

`coupling-v3-ctest.txt`: all seven standalone CTests passed (port, vein, multiport, exchange, adaptive, driver, junction). These tests do not compile the native adapter. `coupling-v3-native-config.txt`: full configure failed at Eigen3. No native or physiological acceptance claimed. No previous verified large case was rerun.

## Reproduce

```
cmake -S . -B build-port -DEONCARDIO1D_PORT_TESTS_ONLY=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-port -j
ctest --test-dir build-port --output-on-failure
```

With native dependencies installed and the real EONCardio0D checkout available:

```
cmake -S . -B build-native -DHREATS_BUILD_TESTS=ON -DHREATS_STRICT_FP=ON -DHREATS_NATIVE=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF -DEONCARDIO0D_SOURCE_DIR=/path/to/EONCardio0D
cmake --build build-native -j
ctest --test-dir build-native --output-on-failure
```

Run only changed paths and outstanding verification; reuse previously accepted evidence. Keep raw test and case outputs and report actual failures.
