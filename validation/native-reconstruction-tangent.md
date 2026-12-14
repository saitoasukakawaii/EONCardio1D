# MONO-03b: native spatial MUSCL reconstruction directions

Fixed-material directions of the actual spatial reconstruction at Hancock
predictor dt=0, with no change to the production explicit solver. The
caller provides full-vessel cell states and directions, cell and face
materials and output scratch; the implementation allocates no buffers.
It returns both reconstructed face states and directions, and the central
limited-field and flow gradients. The former is an area gradient on the
ordinary arterial path and a pressure gradient on the balanced paths.

## Limiter contract

Legacy reconstruction retains the actual kappa=1/3 asymmetric slopes,
native Superbee/xi_R primal and 1e-22 denominator fallback. MC retains the
symmetric min/max increment. Fixed zero endpoint differences follow the
native convention, including the nonzero tiny legacy slope on a positive
last-cell stencil. For ordinary elastic arteries limit area. For
well-balanced arteries and veins limit the transmural pressure field and
map it back through the face-specific wall law, with dA/dp=1/(dp/dA).
No derivative of the venous inverse iteration is claimed.

Each cell reports two flags:
- smooth=true: local branch derivative is suitable for the linear JVP
  composition in this module's fixed-material scope.
- smooth=false, directional=true: an active-branch derivative away from
  a tie or a forward directional derivative at a continuous exact tie.
  Do not assume a linear map across switching directions.
- directional=false: legacy small-denominator or fallback sign switch
  may be discontinuous; returned active-branch data must not be used as
  a derivative. Reject or select a separate safeguarded nonlinear method.

Near ties are conservatively flagged. Positive finite subcritical cell
and reconstructed face states are required; material or geometry
perturbations, finite Hancock dt, valves, stenosis histories and
boundary/node elimination are outside this kernel's scope. Output
scratch must be discarded on exception.

## Qualification

Strict C++20 Release with -Wall -Wextra -Wpedantic -fno-fast-math
-ffp-contract=off and ASan+UBSan actually passed locally:
84 smooth limiter configurations (including additivity/homogeneity),
24 continuous tie tests, 5 endpoint/discontinuity guard checks,
36 five-cell vessel configurations (180 cells), 8 invalid inputs,
and the single-cell endpoint convention for both limiters.
Maximum scaled primal discrepancy 2.19248661798e-16;
maximum scaled direction discrepancy 5.33333333053e-8, including
first-order one-sided finite differences at continuous ties.
The local reference uses native limiter functions and fixed wall laws.

Verified production Git blob identities:
limiters.h 0034033799a9bfbdbbd04a6f13881a884b81d559;
VeinLaw.h 455b125ad876dc0ec9a757827f1eb62e4ba5210c;
SpatialTangent.hpp 23d4d9e4525d372b6f7ec421f8071c92f7fd33f0.
New locally tested blobs:
ReconstructionTangent.hpp aae578bf3afb770adee23d252925fc9266356cb1;
reconstruction_tangent.cpp 4c9a468bfd2a930ff3d44047fb78d4528e0cc65c.

Native CTest compares against the actual
Artery::reconstructCellBoundaryValue(...,0.,...) with one- and
five-cell tapered vessels, legacy and MC, ordinary/balanced arteries and
veins, three profiles and both flow signs: 72 planned configurations
and 216 cells. The native driver was not compiled locally because
yaml-cpp/FFTW development headers are absent. Targeted strict Serial and
OpenMP CI must execute and pass before merge.

Next: consistent stateless characteristic node/port elimination,
then composed cell residual JVP and nondifferentiable-branch policy.
No complete network Jacobian, implicit solver, or performance claim.
