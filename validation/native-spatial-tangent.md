# MONO-03a: fixed-material face and source directions

This increment adds local analytic directional derivatives, independently
of the residual evaluator and existing explicit numerical kernels.
Input is a reconstructed face area and signed axial flow, their
directions, and fixed material parameters. It does NOT yet differentiate
MUSCL reconstruction, slope limiting, boundary/node elimination, history,
or the full cell residual. Do not use it as a full-network JVP.

The subcritical HLL middle flux includes derivatives of both wave speeds,
the arterial shock correction (using the existing factored divided
difference), and venous min/max wave bounds. Exact ties select the
forward directional branch and near ties conservatively set smooth=false.
A near-tie derivative uses the selected primal branch and is not promised
to be the finite-step one-sided secant across a switch. Even at ties where
the flux derivative happens to be linear, no general smooth-JVP guarantee
is made. Only smooth branches are tested for additivity/homogeneity.
Supersonic, nonfinite or nonpositive-area inputs are rejected.

The ordinary arterial source is the native zero-Hancock-predictor source.
The well-balanced arterial and venous source differentiates the common
equilibrium pressure geometry term using dPhi/dp=A/rho, not the numerical
inverse iteration; material geometry, density and viscosity stay fixed.

## Local qualification

Actual strict C++20 Release and ASan+UBSan builds ran successfully:
- 288 smooth HLL face configurations (arterial and collapsible venous).
- 2 explicit equal-state branch ties with forward-direction checks.
- 75 ordinary or balanced source configurations, including tapered
  material changes and signed flow.
- 8 invalid-input rejections.
- Maximum scaled primal discrepancy: 6.88502696537e-15.
- Maximum scaled directional discrepancy: 4.76605209769e-8
  (gate 2e-7 for finite-difference checks).
- Smooth direction additivity and homogeneity passed.

The local tests use exact main HllFlux.h and VeinLaw.h Git blobs
8f0d6504be8e716fb1e6e7f202a0ebfcabab46f4 and
455b125ad876dc0ec9a757827f1eb62e4ba5210c.
Tested new blobs:
SpatialTangent.hpp 23d4d9e4525d372b6f7ec421f8071c92f7fd33f0;
spatial_tangent.cpp c5de3f35f355ddee9e7a5a31e4c61c3f51fc6d2f.

The additional native driver prescribes reconstructed faces and cell
states to the actual Artery::RHS at dt=0, independently extracts interior
flux and two source terms, and compares their values and directional
finite differences across 54 planned cases (ordinary artery,
well-balanced artery, and vein, tapered geometry). This native test
has not run locally: yaml-cpp/FFTW development headers are unavailable.
Serial/OpenMP targeted CI must pass before merge.

No production stepping, time integration or previously accepted
literature trajectory changes are introduced.
Next: consistent MUSCL limiter/face reconstruction directions, then
node/port tangent elimination and full spatial Jacobian-vector products.
