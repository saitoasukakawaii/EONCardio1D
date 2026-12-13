# Coupling interface preview

The original source archive has not yet been fully imported. Native adapter source, interfaces, native tests and their integration patches are available; the complete original network implementation and input data remain in the supplied local Git bundle. Do not treat this branch as a complete or validated physiological solver.

The preview build runs independent C++ tests without external dependencies. An optional test compiles the actual EONCardio0D numerical kernel (network, RK4, Mynard, coronary) from the exact pinned upstream checkout and verifies 80 backward-Euler steps against an independent two-port R-C reference. It checks port ordering, pressure, stored volume, full response matrix, repeatability, rollback and invalid binding rejection. This is not native 1D or physiological validation.

```sh
git clone https://github.com/saitoasukakawaii/EONCardio0D.git upstream-cardio0d
git -C upstream-cardio0d checkout 01d285332ca03dda19558f3aeb7b230e3ce13f57
cmake -S preview -B build-preview -DCMAKE_BUILD_TYPE=Release -DEONCARDIO0D_SOURCE_DIR="$PWD/upstream-cardio0d"
cmake --build build-preview --parallel 2
ctest --test-dir build-preview --output-on-failure
```

The full native build still requires the original baseline, Eigen3, yaml-cpp and FFTW3. No previously reported mock result establishes full-network validation.
