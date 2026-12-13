# COUPLE1D-06–15 — v4 qualification

## Changes

- Both domain adapters expose `commitPrepared() noexcept`; the generic closed-loop driver requires nonthrowing rollback and prepared commit at compile time. Caller must have exclusive ownership and both trials must be present. Public `commit()` still rejects missing trials.
- Every constant-flux macro-window is checked for per-port volume, sum of ports versus the reported domain exchange, and static pressure work identity. These checks do not imply total mechanical energy conservation. The added driver regression injects mutually cancelling port errors, false aggregate transfers, and false work; every case must roll back.
- Duplicate 1D port IDs are rejected in the 0D bridge.
- A dependency-free preview can compile the actual upstream 0D numerical kernel from a specified checkout (no YAML/JSON parser) and test the backward-Euler Junction adapter. The reference has two resistors and one compliance with an independent analytical update and full 2x2 Jacobian, alternating flow directions over 80 steps.
- CMake accepts an explicitly staged Eigen header root, checks its version and creates the actual interface target. Eigen 3.4.0 was discovered in the local CasADi distribution. No replacement header, stub, or fabricated dependency was used.

## Verified evidence

- Local changed `coupling-driver` CTest: PASS (including new failure injection). Other previously passed unchanged tests were not rerun.
- GitHub Actions [run 49111375953](https://github.com/saitoasukakawaii/EONCardio1D/actions/runs/49111375953), commit `03ce176c5d466e62b637bbb4a140c259a98851bf`: actual pinned EONCardio0D numerical kernel compiled and linked, `coupling-driver` and `coupling-cardio0d-bridge` both PASS, 2/2. Upstream pinned SHA `01d285332ca03dda19558f3aeb7b230e3ce13f57`.
- Local full configuration with real Eigen 3.4 headers passed Eigen discovery, then stopped at missing yaml-cpp 0.8. FFTW development dependency still missing. Full 1D native build, viscoelastic and parallel native integration, physiological closed-loop, literature reproduction remain unverified. The BE bridge does not support the RK4/Mynard dynamic heart backend.

## Upload and native integration

GitHub preview branch contains the real `CoupledNetwork.cpp`, coupling headers, test sources, Eigen discovery, and the original baseline modification patch. All transferred principal source blobs were checked against the local source SHA. The original 314-file archive and full project have not been imported remotely because the local Git network cannot resolve GitHub; no unrelated repository has been substituted. The local v4 Git bundle contains full source, supplied input data and remote main bootstrap ancestry. Push from an authenticated Git client without force. Do not merge the preview as a complete native solver.

## Build

Standalone reference with exact 0D checkout:

```sh
cmake -S preview -B build-preview -DCMAKE_BUILD_TYPE=Release -DEONCARDIO0D_SOURCE_DIR=/path/to/pinned/EONCardio0D
cmake --build build-preview --parallel 2
ctest --test-dir build-preview -R '^coupling-cardio0d-bridge$|^coupling-driver$' --output-on-failure
```

Native build (requires gfortran, pkg-config, yaml-cpp >=0.8, Eigen >=3.4, FFTW3 and optional JsonCpp for full upstream 0D library):

```sh
cmake -S . -B build -DHREATS_BUILD_TESTS=ON -DHREATS_NATIVE=OFF -DHREATS_STRICT_FP=ON -DUSE_OpenMP=OFF -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF -DEONCARDIO0D_SOURCE_DIR=/path/to/pinned/EONCardio0D
cmake --build build --parallel 2
ctest --test-dir build -R 'coupling-network|coupling-closed-loop|coupling-cardio0d-bridge' --output-on-failure
```

For a staged Eigen root with no CMake package, pass `-DEONCARDIO1D_EIGEN_INCLUDE_DIR=/path/to/eigen3` instead of inventing package files.
