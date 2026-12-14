# MONO-04a: fixed-material pressure and outflow port directions

Adds a local derivative of the native elastic characteristic boundary root.
The pressure/outflow command and the reconstructed interior face state
may have directions; material and external/reference pressure stay
fixed. The existing production solvePort is reused for primal solves.
linearizePortSample accepts an already solved sample and independently
checks its command, wall law, outgoing invariant, wave speed and local
impedance before evaluating a direction. No root iterations are
differentiated and no network state is published.

Use s=-1 at the inlet and s=+1 at the outlet. Define outward velocity
u=s*Q_axial/A, outgoing invariant w=u_i+I(A_i), I'(A)=c/A.
The solved face satisfies Q_out=A*(w-I(A)).
For fixed materials:

    dw = (s*dQ_i+(c_i-u_i)*dA_i)/A_i
    dQ_out = A*dw+(u-c)*dA
    dp/dA = rho*c^2/A

For prescribed pressure use dp=dCommand and dA=dp/(dp/dA).
For prescribed outward flow use dQ_out=dCommand and
dA=(A*dw-dQ_out)/(c-u).
The axial mass flux is s*Q_out; the momentum flux is
Q_axial^2/A+Phi(A). Differentiate the latter using dPhi/dA=c^2.
The returned PortDirection keeps outward and axial conventions separate.

Both reconstructed interior and solved face must have
c-abs(u)>1e-8*c. This explicit sonic margin is a conservative derivative
eligibility guard, not a new restriction on the production explicit
port solver. Nonfinite, nonpositive, infeasible or inconsistent
samples are rejected. Absorbing and impedance commands, variable
material/geometry, moving reference pressure, viscous history, nodes,
and a full-network JVP are outside this first increment.
For veins the derivative uses the mathematical invariant derivative;
it is not a derivative of finite quadrature or inverse iteration.

## Qualification

Actual standalone C++20 strict Release and ASan+UBSan executions passed:
- 288 cases: arterial/venous, inlet/outlet, 3 area ratios, forward/zero/
  reverse outward velocity, pressure/outflow control and 4 directions.
- 17 invalid/unsupported/infeasible or near-sonic input rejections.
- Manufactured roots, independent characteristic differential,
  controlled-variable constraints, axial sign, mass and momentum flux,
  fresh versus reused root, additivity and homogeneity.
- Maximum scaled primal discrepancy 2.82344315751e-13;
  maximum scaled directional discrepancy 1.43222345883e-10;
  maximum scaled linearity discrepancy 1.77068608332e-16.
- Strict finite-difference gate 3e-7; linearity gate 1e-13.
Exact production Git blobs used locally:
Port.hpp 9a29f1f2ef23740eaa2088a84d307ae376bcbfa5;
VeinLaw.h 455b125ad876dc0ec9a757827f1eb62e4ba5210c;
SpatialTangent.hpp 23d4d9e4525d372b6f7ec421f8071c92f7fd33f0.
Locally tested new blobs:
PortTangent.hpp 5059e4050dcde9ac3074ad797de90b9679e361fd;
port_tangent.cpp 9d76a338500d21a0bad6dfce09142978944c2ae6.

The additional native test constructs actual tapered Artery objects,
uses their wall/characteristic callbacks in solvePort, and directly
extracts both boundary fluxes from Artery::RHS with predictor dt=0.
It covers 144 planned cases. That driver has not been compiled or
executed locally because yaml-cpp/FFTW development headers are absent.
Targeted Serial/OpenMP CI must execute and pass before merge.

No existing production stepping behavior is modified. Do not infer
a full network Jacobian or monolithic solver from this local result.
Next: eliminate ordinary and resistive stateless junction tangents,
then compose reconstruction, node/port, flux and source directions.
