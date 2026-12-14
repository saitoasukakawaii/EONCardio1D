# JUNCTION-06c: opt-in transactional stenosis integration

Candidate integration of the corrected native configuration (#24), history
transactions (#25), signed local solver (#26) and paired qualification
framework (#27). Do not merge until all these dependencies and the targeted
native transaction checks pass. No change to the default stateless or legacy
standalone node solve.

## Scope

Set `solver.couplingStenosis: true` to opt in. A stenosis remains a distal
one-parent/one-daughter node, initialized using the checked existing
`stenosis rate` or `As`, and `Ls` configuration. Only equal-density elastic
arterial faces are supported. Viscoelastic or venous stenosis, overlapping
junction resistance or venous valve, and dynamic pressurization are rejected.
Stateful LTS is still refused. A future LTS implementation must explicitly
account for the inertial history on shared microticks.

## Transaction and audit

The reconstructed face state is fixed for each substep. Read-only
characteristic callbacks solve for a shared signed Q with BE inertia.
The normal legacy node dispatch, common-head audit and conservative
stateless refinement skip stenoses; each uses a dedicated pressure-loss
audit instead. Check characteristic compatibility, actual wall law,
subcriticality, face CFL, exact opposite outward flows and total head
against the configured linear, quadratic and inertial loss. The audit also
independently verifies returned headDrop, resistiveDrop, inertialDrop,
residual, analytic residualDerivative, and each local dissipated-work,
storage-change and backward-Euler-defect term against the native wall law
and coefficients. Only publish the qualified face states and update Qold
after that audit. The enclosing
vessel and node snapshots restore them together on replacement or failure
(including a later external boundary failure).

StepResult.stenoses records each node's last local sample, signed volume,
resistive dissipation, signed change in inertial energy, backward-Euler
defect, and total head work. These are local/window diagnostics, not a
global energy convergence or clinical accuracy claim. EON1D checkpoint
v2 binds the history to the actual stateful node layout and upstream
published face flow; stateless v1 is unchanged. Clone and restore require
accepted state, and restore validates before publication.

## Qualification gates

The new real-library test uses two stenoses (50%, 80% area reduction)
in a three-vessel network with unequal mesh lengths per cell. It covers
both flow directions, exact signed interface continuity, local and window
work balance, telescoping inertial energy, volume conservation, explicit
rollback, repeat trials, partial-window failure after a completed substep,
later external boundary failure, version-2 restart and clone equivalence,
invalid history rejection without mutation, pressure-waveform trials,
opt-in and incompatible configuration rejection, and the LTS refusal.
Serial and checked OpenMP lanes are tested. A dedicated CI builds only
these and affected compatibility tests, not accepted long literature
or large-network simulations.

Locally recompiled and ran three existing dependency-free helpers against
their exact Git blob identities: geometry (four severity cases, inviscid
limit, 27 invalid inputs), history (11 invalid sections and exact replay),
and characteristic (180 affine + 30 nonlinear cases, 12 invalid inputs).
All passed. These are prerequisite regression checks, NOT execution of
the newly integrated native network. The local container cannot resolve
GitHub DNS and lacks yaml-cpp/FFTW development headers. Full native build
and runtime checks remain pending CI.

This opt-in implementation is an integration candidate, not a claim of
production readiness, full 0D–1D closed-loop qualification, or monolithic
Jacobian support.
