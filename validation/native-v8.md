# COUPLE1D-21/22/24 — v8 native qualification

Base: v7, merged PR #2 (`49349513cca61fb53123a1b8b617560240a046ca`),
source tree `78ce93ca3301091d4c2248256b4df9d1ed3e2e2c`.

## Venous check valve (COUPLE1D-21)

New opt-in `venousValves` entries in `CoupledNetwork` configure a massless,
stateless, one-way interface between two elastic veins. Positive flow goes
from parent to daughter; total pressure `H=p+rho*u^2/2` has an open drop
`H_parent-H_daughter=crackingPressure+resistance*Q`. When the valve closes,
`Q=0` and the total pressure difference may be below cracking pressure.
The two characteristics are resolved on the subcritical branch with equal
and opposite outward flux. The derivative of total pressure along the
outgoing characteristic is `-rho*c/A`, including under collapse. The valve
has no independent storage, inertance, leaflet dynamics or regurgitation.
No valve dissipation is counted twice as a junction resistance. `StepResult`
reports forward integrated volume, positive total-pressure loss work, and
open duration; the ledger is not a claim of global energy conservation.

Local analytic checks: open/closed complementarity, exact flux pairing,
nonnegative loss, and rejection of infeasible supercritical states. Native
collapsed-vein checks: positive/negative pressure differences, switching,
rollback, exact clone/restart replay, invalid junction and duplicate loss
rejection. In a 0.4 s pressure-reversal experiment 369 substeps opened and
352 closed, cumulative mass error 7.91e-22 m^3 and loss work 1.78e-8 J.
Serial and two-thread OpenMP trajectories agree exactly in the tested
configuration. These are synthetic numerical tests, not valve physiology.

## Boileau et al. 2015 (COUPLE1D-22, first of six benchmarks)

Source: https://doi.org/10.1002/cnm.2732, section 4.1, Table II, Eq. 14-15.
Author dataset: https://doi.org/10.6084/m9.figshare.1586944.
Reference geometry 10 m, radius 0.01 m, wall thickness 0.0015 m, Young's
modulus 400 kPa, density 1050 kg/m^3, viscosity 0 or 0.004 Pa s, profile order
9, zero gauge/diastolic/external pressure. A Gaussian inlet flow (1 mL/s
peak) and a nonreflecting characteristic outlet are imposed. Poisson ratio
0.5 gives the reported initial wave speed (~6.17 m/s). The actual nonlinear
finite-volume solver is compared with the linearized analytical reference,
not with digitized figures or the authors' six native numerical solutions.

The original limiter is kept as the default. In this benchmark it is too
dissipative: 4000 cells retain only 88.8% of the analytical incident peak at
1.5 s. An opt-in symmetric MC slope reconstruction (`reconstruction: mc`)
reduces this error to 2.51% at 4000 cells and 0.841% at 8000 cells. The 8000-cell
viscous case also meets the independent 1% peak-envelope tolerance using
Eq. 15. See `native-v8-boileau.json` for all 14 runs, raw-data SHA-256, spatial
peak positions and amplitudes. All cases ran through 1.8 s. The final
inviscid residual pressure is less than 1e-5 of the incident peak, which is
our separate absorbing-outlet gate. Viscous residuals need not vanish after
the pulse exits. This closes only the first analytical benchmark at the
specified finest mesh; the other five cases and author-data comparison are
still open. No claim of second-order coupled full-network convergence.

## Cross-repository compatibility (COUPLE1D-24)

`cloneCommitted`, `checkpointCommitted`, `restoreCommitted` are native
library APIs. Their versioned EON1D 1 state record uses max_digits10 decimal
precision and exact YAML configuration identity. It includes the accepted
clock, storage, all saved mutable arrays, boundary states, viscoelastic
history and numerical caches. Restore verifies shape, finiteness, positive
areas and independent velocity/wave speed consistency, inventory and CFL,
then publishes atomically. Identical-configuration restart is supported;
no cross-version or cross-platform checkpoint equivalence is asserted.
The ideal check valve adds no hidden dynamical state. No in-flight trial may
be cloned or serialized. Native tests exercise truncated data, wrong
geometry, clone isolation and deterministic continuation.

`coupling-interop.yml` builds the original EONCardioCoupling adapter against
the current 1D sources at pinned upstream main and development refs,
without the historical clone/state compatibility patches. Check CI for
actual pass/fail status. 3D ALE/FSI coupling has not been validated.

## Reproduction

Build with HREATS_BUILD_TESTS=ON, HREATS_STRICT_FP=ON, HREATS_NATIVE=OFF.
Run the targeted `coupling-valve`, `coupling-valve-network`,
`coupling-network` CTests. To reproduce the spatial runs (not automatic CI,
which should not rerun the large sweep):

```
for n in 1000 2000 4000; do
  for mu in 0 0.004; do
    build/boileau-single-pulse "$n" "$mu" "pulse-$n-$mu.csv" legacy
  done
done
for n in 1000 2000 4000 8000; do
  for mu in 0 0.004; do
    build/boileau-single-pulse "$n" "$mu" "mc-$n-$mu.csv" mc
  done
done
python tests/audit_boileau_pulse.py .
```
