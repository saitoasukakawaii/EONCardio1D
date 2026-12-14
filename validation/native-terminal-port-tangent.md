# MONO-04b: absorbing and passive affine impedance port directions

Stacked on MONO-04a (#33), without modifying its branch or the production
time step. The new API returns the same PortDirection type. It reuses the
native solveAbsorbingPort / solveImpedancePort kernels for the primal; the
sample reuse path checks both characteristics or the affine constraint,
wall law, wave speed and local characteristic slope. All units are SI.

At fixed wall material and wall-pressure offset let s=-1/+1 at inlet/outlet,
u=s*Q_axial/A, q=Q_out, w=u+I(A), dp/dA=rho*c^2/A and I'(A)=c/A.
The derivative of the reconstructed outgoing characteristic is
dw=(s*dQi+(ci-ui)*dAi)/Ai.

For p=b+Z*q:
    dA=(db+q*dZ+Z*A*dw)/(dp/dA+Z*(c-u))
    dq=A*dw+(u-c)*dA
Z>=0, and dZ must be zero when Z=0 (two-sided direction in admissible
domain). The denominator is strictly positive in the subcritical domain.
This is an instantaneous affine impedance, not an RCR history tangent.

For absorbing, the prescribed zero-flow reference pressure b gives Aref.
The incoming characteristic is u-I(A)=-I(Aref). Hence:
    dIref=db/(rho*c_ref)
    dA=A*(dw+dIref)/(2*c)
    dq=u*dA+A*(dw-dIref)/2
The command reference pressure can vary; the wall-law offset cannot.
Both modes use dp=(dp/dA)*dA, signed axial flow s*q, and the same
physical mass and momentum flux directions as MONO-04a. The near-sonic
guard is unchanged. No material directions, viscous history, junction
tangent, full network JVP or full implicit stepping is claimed.

## Required qualification (pending, not executed in this commit)

- Standalone: 720 direction cases across two wall laws, both ends, three
  area ratios, reverse/zero/forward flow, absorbing and Z=0/.25/4 times
  characteristic impedance, and five direction combinations; 14 rejected
  invalid inputs/samples. Richardson central differences, linearity,
  analytic constraints and reuse checks.
- Native: 288 cases using Artery callbacks and actual RHS flux buffers
  with zero Hancock predictor step, strict Serial and OpenMP.
- Targeted workflow records commit, source hashes and verbose CTest logs.
  No unrelated long-cycle literature test is requested by this workflow.

Do not merge until MONO-04a is accepted and merged, this branch is aligned
to main, the new strict native receipts are available and affected CI passes.
