# Source-bound junction Jacobian and stenosis loss audit

Follow-up to the native Eigen removal. The previous revision intentionally
retained the historical residual; this revision corrects a separate model
implementation defect in `solveStenosis`.

The initialized coefficients in `NetNode::initialStenosis` correspond to
linear viscous loss, quadratic signed loss, and inertial loss, respectively.
The residual now uses

    dp = coef1*Q + coef2*Q*abs(Q) + coef3*(Q-Qold)/dt

and its analytic flow derivative uses

    d(dp)/dQ = coef1 + 2*coef2*abs(Q) + coef3/dt

including the zero-flow limit. Previously the quadratic term mistakenly
used coef1 even though coef2 was calculated. This is a behavior-changing
bug fix; prior stenosis-specific trajectories are not validation of the
corrected law. Other node equations and coefficient initialization are
unchanged. This is not an independent clinical/experimental validation of
the pressure-loss model.

## Reproduce

    python3 tests/audit_junction_jacobians.py

The script extracts nine local functors and eight methods from the current
checkout, including the endpoint variance accessor. It uses the vein, cuff
and Womersley headers and the junction vector and matrix types in a deterministic storage
fixture, so the check is independent of YAML and Fortran. It does not
test the outer network integrator, actual Artery construction, or nodal
state publication. Extraction fails closed if expected source patterns
are no longer unique.

The 164 states include arterial, venous and mixed connections, cuffed
parents, Womersley junctions with distinct fixed endpoint variances, and
arterial stenosis. They cover unequal densities, stiffnesses, areas and
resistances, and forward, reverse, mixed and zero flow. Every Jacobian entry is compared
against a two-step central difference of the actual residual, scaled by
its numerical row maximum. The gate is 3e-7. Two step sizes remove the
leading O(h) error in the central difference of Q*abs(Q) at zero. A
separate dimensional stenosis-pressure oracle varies coef2 independently.

## Local evidence

Source revision: 4f36acdb3f50678e815c6f01ee742beca680e862.
The local standalone compilation used extracted production snippets with
comments/leading whitespace stripped for transport; the CI script reads
the complete source files. Baseline fails the independent pressure loss
test. Correcting the residual alone (leaving the old derivative) fails the
Jacobian gate (row-scaled error 0.0298622). Correcting both passes all
100 states, with maximum row-scaled error 2.37390875451e-9; stenosis
maximum 1.27799701413e-10. Tested script blob:
e5dcc19604797a085705d30d0442ddc531c19ddc.

Full native C++/Fortran CI, full network stenosis-specific regression and
any required publication-specific stenosis validation remain separate gates.
Do not restart unrelated previously accepted large-network simulations
solely for this local correction.
