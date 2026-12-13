# Coupling v1 verification receipt

Performed in the available local Linux container, GCC 14.2.0, CMake 3.31.

| Check | Result |
| --- | --- |
| CMake port-only configuration and Release build | PASS |
| `coupling-port` (arterial P/Q, direction, tangent, invalid input, units) | PASS |
| `coupling-vein` (native venous law, collapse, P/Q round-trip, tangent) | PASS |
| Original `tests/vein.cpp`, built directly with GCC | PASS |
| Both new port tests with `-Wall -Wextra -Werror` | PASS |
| Public `CoupledNetwork.hpp` dependency-free syntax check | PASS |
| Full native CMake configuration | BLOCKED: Eigen3 CMake package, yaml-cpp 0.8 and FFTW3 development pkg-config dependency absent; network unavailable |
| Native transactional, RCR and legacy full integration tests | NOT RUN |
| GitHub CI | NOT RUN: no remote commit |

The port tests actually ran; they do not prove the integrated solver is
correct. The `coupling-network` test and GitHub Actions native job are
provided for the next verification gate. The full original source and input
archive are preserved, with copyright notices intact. No new license is
asserted for the original code.
