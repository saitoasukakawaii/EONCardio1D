# Native stenosis configuration preflight

Fail closed before creating a stenosis node. Invalid geometry previously
could terminate the process with EXIT_SUCCESS, and a marked vessel at a
terminal or branching node could be silently ignored. A simultaneous
junction resistance could overwrite the stenosis dispatch.

The native configuration requires a one-parent, one-daughter arterial
junction. Use exactly one of `stenosis rate` (area reduction in [0,1))
or `As` (m2, positive and no larger than the upstream reference area).
`Ls` must be finite and nonnegative; blood density must be positive,
viscosity nonnegative. Reference radius is the upstream distal radius
(R0, Rd, or the last RLists value for explicit geometry). Do not specify
upstream R_distal or downstream R_proximal on this same junction, even
with zero values: their presence selects a different legacy solver.
All coefficients must be finite and nonnegative. A failed initialization
does not publish new coefficients or reset Qold.

The coefficients retain the existing formulas and arithmetic ordering for
ordinary valid inputs. This change does not modify the time-stepping or
stenosis pressure residual; the separate quadratic correction is PR #22.
Transactional CoupledNetwork stenosis is developed separately in Draft PR #28 and remains unqualified until its native integration CI passes.

## Tests

The standalone C++20 geometry test was run locally with g++ -O2,
-Wall -Wextra -Wpedantic -fno-fast-math and with ASan+UBSan.
Both passed four severity cases, an inviscid zero-length limit, and
27 invalid inputs. Git blob hashes of locally tested files:
- StenosisGeometry.hpp: 14563f6cd6ca81911fb2f3a7a2bd9f40c6dc2165
- coupling_stenosis_geometry.cpp: c656d7a37aee63854ee2fc447e512494d64dea93

Native YAML/dispatch test includes four valid configurations (including
stenosis at the second internal junction of a three-vessel chain),
13 invalid configurations (including a fully specified terminal stenosis)
and failed-initialization state preservation.
It is registered with CTest and awaits native CI; the full native
library cannot be built in the local environment lacking yaml-cpp
and FFTW development packages.
