# Native junction root solver (Eigen removal)

The native 1D target and legacy CLI no longer discover, fetch, include or
link Eigen. The public EON::Cardio1D coupling API and existing input format
remain unchanged. YAML, FFTW/Fortran and optional dependencies are unchanged.

The 4/6/8 unknown systems in boundaryConditions.cpp and the 4 unknown
stenosis system in ArteryNode.cpp now use a self-contained, fixed-capacity
solver. No dynamic allocation or shared scratch is used in the small
linear algebra. Characteristic-derived velocity/flow scales and initial
area scales nondimensionalize the columns; fixed row scales normalize
the different characteristic, mass and head equations. Analytic Jacobians
are solved with scaled partial pivoting; positivity-preserving backtracking
and a normalized steepest-descent fallback require residual reduction.
Success requires a scaled residual threshold, not merely a small step.
No failed iterate is returned or published. Checked transactional callers
can roll back; the legacy CLI now fails rather than silently accepting a
nonconverged node (legacy OpenMP failure propagation is not redesigned).

The residual equations and conservation audits are retained. The legacy
stenosis Jacobian's flow derivative is corrected to match its existing
residual, including the historical coef1 quadratic term. This is not a
new physical stenosis law or a validation of that historical coefficient.

The standalone manufactured tests cover 4, 6 and 8 unknowns, unequal
area scales, convergence, singular input, invalid area, evaluation-budget
exhaustion and unchanged inputs on failure. Native CI removes the Eigen
package install, disables find_package(Eigen3), checks native compiler
dependency files, and exercises the existing network tests plus the
short mixed arterial/venous junction regression. Interoperability CI
also configures without Eigen. Historical validation documents may still
refer to the dependency and original reference implementation.

A different nonlinear algorithm can change last-bit results. Do not
assert byte-identical old trajectories, higher order, performance gain
or qualification of a new large case based solely on these changes.
No prior accepted long trajectory is regenerated for this increment.
