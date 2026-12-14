# JUNCTION-06b: native stenosis solver equivalence

Compare the actual corrected four-variable `solveStenosis` from the
native library with the new scalar `solveStenosisCharacteristic` on the
same reconstructed face inputs. This is a local node equivalence gate,
not a complete coupled-network or literature validation.

The native baseline is the accepted main merge d0edc0f8755c40862594bd2d95f1e4e6bb789f3a
(#22 + #23). The candidate header comes from the current checkout.
CMake links the real native VesselPlan, Artery, NetNode and boundary
source; both candidate callbacks use the native constitutive functions
and the same native Port.hpp. The test injects deterministic admissible
reconstructed interface states rather than evolving a network.

## Matrix

2 unequal geometry/stiffness combinations, 3 area reductions (0%, 50%,
80%), 5 signed target flows, 3 signed previous flows, 2 time steps,
and 2 predictor perturbations = 360 paired states. The zero area
reduction retains the existing linear and inertial loss formulas;
it is not assumed to have zero total pressure loss.

Manufacture target face areas and signed flow, then compute the
required reference pressure offset and outgoing characteristics from
independent arterial formulas. Both solvers start from the same
perturbed predictor. The native solution must publish its own history;
the candidate must leave the caller state and predictors unchanged.

The independent Python audit reconstructs the reference geometry,
loss coefficients, wall pressure, outgoing characteristics, total head,
tangent and energy ledger directly from SI receipts. It requires all
360 unique cases. Predeclared gates:
- Each computed signed flow and new-vs-native flow difference: <= 2e-14 m3/s.
- Native upstream/downstream flow mismatch: <= 1e-14 m3/s;
  candidate opposite outward flow equality is exact.
- Area relative error and solver equivalence: <= 1e-8.
- Total-pressure loss residual: <= 2e-6 Pa + 2e-10 times expected loss.
- Outgoing characteristic error: <= 1e-9 + 1e-10 times invariant magnitude.
- Independent energy balance and local residual tangent checks.

## Reproduce

Before dependency branches merge, use a separately checked-out native
baseline; after integration, omit EON_STENOSIS_NATIVE_ROOT to use the
current source tree.

    cmake -S validation/stenosis-equivalence -B build-compare -DCMAKE_BUILD_TYPE=Release -DEON_STENOSIS_NATIVE_ROOT=/path/to/accepted/native
    cmake --build build-compare --target stenosis-equivalence --parallel 2
    python3 validation/stenosis-equivalence/audit.py --self-test
    build-compare/stenosis-equivalence paired.csv
    python3 validation/stenosis-equivalence/audit.py paired.csv audit.json

Local Python auditor execution passed all 360 algebraic fixture records
and rejected 10 corrupted, missing or duplicate receipts. Its tested
Git blob is f2d26d713ab81ace1f6c987a97a1c5591c184790.
Those fixtures are synthetic and do not establish C++ solver equivalence.
Full native compilation and the paired records remain pending CI:
the local environment lacks GitHub DNS access and the yaml-cpp and FFTW
development headers. CI stores source identities, raw paired CSV and
independent JSON metrics. No production kernel is changed in this
increment and no accepted long trajectory is recomputed.
