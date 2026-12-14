# JUNCTION-06a: signed stenosis characteristic solve

This increment adds a standalone coupling kernel, not a replacement for
the accepted legacy native node solve and not an enabled CoupledNetwork
feature. It is stacked on the stateful history foundation (#25); #22–24
still provide separate pressure-law, network and configuration gates.

For a one-parent, one-daughter subcritical elastic arterial junction,
the same signed axial flow Q is imposed on both faces. The callbacks
receive outward flow Q and -Q from fixed reconstructed interior states.
With total pressure H=p+rho*u^2/2, solve

    F(Q)=H_up(Q)-H_down(-Q)-K1*Q-K2*Q*abs(Q)-K3*(Q-Qold)/dt=0.

On each outgoing characteristic dH/dQ_out=-rho*c/A. Thus

    F'(Q)=-rho*(c_up/A_up+c_down/A_down)
          -K1-2*K2*abs(Q)-K3/dt < 0

on a connected admissible subcritical branch. The scalar Newton solve
uses bounded backtracking, checks positive finite area and wave speed,
rejects non-subcritical or inconsistent callback faces, and returns a
qualified root or throws. It neither clamps signed flow nor mutates
accepted history. The caller must publish only the final face samples
and accept Qold transactionally. The tangent is local, not a complete
network JVP or a global interface derivative.

The step ledger separates nonnegative viscous/quadratic dissipation,
signed change in inertial stored energy, and nonnegative backward-Euler
numerical dissipation:

    dt*Q*(H_up-H_down)
      = dt*(K1*Q^2+K2*abs(Q)^3)
        + K3*(Q^2-Qold^2)/2 + K3*(Q-Qold)^2/2

up to the pressure residual times dt*Q. This is a junction ledger, not a
global distributed-flow energy convergence result.

## Local evidence

Strict C++20 Release and ASan+UBSan standalone runs both passed:

- 180 affine characteristic cases against stable closed-form signed
  quadratic roots (zero/linear/quadratic/inertial combinations).
- 30 manufactured nonlinear arterial cases using actual Port.hpp:
  forward, reverse and zero flow, unequal area and stiffness,
  nonzero prior flow, two step sizes; independent wall invariants,
  energy and finite-difference tangent.
- 12 rejected invalid inputs and recovery after an inadmissible old-flow
  guess.
- Maximum nonlinear manufactured flow error: 3.30300497782e-16 m3/s.
- Maximum nonlinear relative residual tangent error: 1.14735110301e-10.

The local Port.hpp Git blob is the exact main source:
9a29f1f2ef23740eaa2088a84d307ae376bcbfa5.
Tested and uploaded blob hashes:
- StenosisCoupling.hpp: 41a3d8b32f12392880ec69e47828369fc98c1f55
- coupling_stenosis_characteristic.cpp: 89a2f73175698bb7f6f59ba32edf368db2fb91cc

Reproduce without yaml-cpp or FFTW:

    cmake -S . -B build-port -DEONCARDIO1D_PORT_TESTS_ONLY=ON -DCMAKE_BUILD_TYPE=Release
    cmake --build build-port --target coupling-stenosis-characteristic-check
    ctest --test-dir build-port -R '^coupling-stenosis-characteristic$' --output-on-failure -V

Or compile the standalone test directly with g++ -std=c++20 -O2
-fno-fast-math -ffp-contract=off -Iinclude.

## Outstanding

The existing CoupledNetwork stenosis prohibition and LTS guard remain.
The next integration must compare this solver with the corrected native
node equations, use explicit per-substep history and exact face
publication, audit the pressure loss instead of common head, prevent
stateless refinement from overriding a stenosis, and test full native
rollback/commit/restart and pressure-waveform stepping. No full-network
stenosis, multirate, clinical, literature or monolithic validation is
claimed. No unrelated large trajectory has been recomputed.
