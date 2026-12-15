# MONO-11: short nonlinear multi-junction qualification

The packed endpoint factors in [MONO-09j](mono-packed-endpoint.md) were
qualified on manufactured inverses, native frozen linear systems, and the
existing one-vessel nonlinear storage loop. This check extends the
nonlinear solve and joint transaction coverage to actual internal junctions.
It does not change the solver, preconditioner defaults, or acceptance gates.

## Scope

`tests/native_monolithic_junction.cpp` uses elastic arterial fixtures with
one cell per vessel and conservative internal junctions. It covers a
three-vessel chain with two internal junctions, a bifurcation, a
trifurcation, and a two-inlet confluence.
Each topology is run with both assignments of its external inlet/outlet
ports to two 0D storage nodes. Multiple ports can share a storage node.
The 0D model includes a return resistance and an external-volume ledger.

Each fixture advances three backward-Euler steps of 1e-4 s. At every
accepted state it compares cell Jacobi, vessel tridiagonal, vessel Schur,
dense junction Schur, and sparse junction Schur solves. Nonzero junction
cross entries and nonempty sparse endpoint factors are required, so the
new checks exercise the correction rather than its zero-junction fallback.

The checks use the existing numerical gates:

- Re-evaluate the complete physical residual and require its scaled
  infinity norm to be at most 1e-10 for every converged candidate.
- Compare preconditioner roots with the cell-Jacobi reference within
  2e-8 times the prescribed state scales.
- Independently sum vessel-cell volumes and the two storage volumes,
  accounting for the external ledger, and require the existing 1e-7 mL
  absolute total-volume tolerance.
- Require solves and frozen inverse applications to preserve accepted
  state. Reject an altered candidate and a stale candidate without
  changing either domain or leaving a prepared trial.
- Restore a serialized committed checkpoint into a fresh network and
  require deterministic nonlinear solve and publication replay.

The strict Serial/OpenMP workflow records the 1D and pinned 0D commits,
source hashes and verbose CTest output. The fixture prints per-case
residual, root comparison, inventory and solver iteration summaries.
The full native CI also includes this CTest when the experimental 0D
residual-network header is available.

## Initial strict native receipt

GNU C++/Fortran 14.2, yaml-cpp 0.8 and FFTW 3.3.10, with the numerical
0D source pinned to `bb85be415e600546023fa84f29c523e1dbc1fe3d`.
The Serial native run passed all eight fixtures: 24 accepted steps,
120 primary solves, 24 serialized replay solves and 72 candidate-rejection
checks. The primary solves performed 240 Newton iterations and 846 GMRES
iterations in total; these are workload observations, not performance gates.

| Quantity | Observed maximum | Acceptance gate |
|---|---:|---:|
| Actual scaled residual | 1.67108549221e-13 | 1e-10 |
| Scaled root difference from cell Jacobi | 6.77626357803e-16 | 2e-8 |
| Independent total-volume defect | 2.56045185054e-15 mL | 1e-7 mL |
| External-ledger change | 0 mL | 1e-12 mL |

Each case retained six or eight nonzero endpoint rows. CI checks on the
uploaded commit supply the Serial/OpenMP integration receipts; see the
associated pull request for those run links and the exact qualified head.

## Limits

This is a short synthetic transaction qualification. One cell per vessel
avoids claiming differentiability of multi-cell MC reconstruction at
limiter switching surfaces. Passing these fixtures does not establish
long-period convergence, time or mesh refinement, super-CFL stability,
valve switching, stateful stenosis, viscoelasticity, physiological
accuracy, or a speedup. The larger branching benchmarks remain frozen
linear qualifications; their results are not nonlinear trajectory evidence.

## Multi-cell time refinement on a bifurcation

The one-cell limits above apply to the original transaction suite.
The same target now also runs a three-vessel MC bifurcation with 3, 5
and 8 cells per vessel. Initial pressures are 3900, 3860 and 3820 Pa
in vessel order. The original PR #46 first Newton guess used a small quadratic area
and cubic flow perturbation to avoid equal slopes. The committed initial
state stays unchanged. Four 1 ms sparse junction Schur steps build one
common accepted state per mesh. Each trajectory clones that state and
copies both storage states, then takes 8, 16, 32 or 64 steps to 8 ms.

For each fixed mesh, D is the maximum absolute difference between
successive final states divided componentwise by the existing state
scales (1e-5 for area and flow, 10 for 0D). Differences must be positive
and decrease. The finest log2(D32/D64) must be in [0.75, 1.25], a
regression band selected after exploratory runs around BE order one.
Each step rechecks the scaled residual (1e-10), closed external ledger
(1e-12 mL) and cumulative volume drift from initial inventory (1e-7 mL).

| Cells per vessel | D16 | D32 | D64 | Finest observed order |
|---:|---:|---:|---:|---:|
| 3 | 4.62284e-4 | 2.57275e-4 | 1.35489e-4 | 0.9251 |
| 5 | 1.09431e-3 | 5.86825e-4 | 3.01166e-4 | 0.9624 |
| 8 | 1.62073e-3 | 9.58682e-4 | 5.25373e-4 | 0.8677 |

These local results measure temporal self-convergence over 4–8 ms.
Spatial convergence and general cold starts remain open. In exploratory
runs starting directly at 0 ms with the same perturbed guess, steps of
0.25 ms on the 3-cell grid and 0.5 ms on the 5- and 8-cell grids
encountered the nonsmooth 1D JVP guard. The shared warm-up isolates
time refinement from those startup failures. The guard remains active.

## Direct cold-start regression after the HLL tangent correction

The startup failures above were reproduced on 195148a. At the first
rejection, both reconstructed states agreed exactly at an interior HLL
face on vessel index 1 (face 1 for M=3,5 and face 3 for M=8). Handling
exact equality alone exposed subsequent ties with roundoff-sized flow
jumps. At equal states HLL reduces to the physical flux for any valid
wave bounds. Both partial derivatives with respect to the bounds vanish.

When the wave selector reports a tie, the linearization holds wave
bounds fixed only for exactly equal areas and |Q_R-Q_L| <= 64 epsilon A c.
The latter is a local characteristic flow scale. For nonzero jumps this
is an approximate Newton operator. Its selection depends only on the
primal state. FluxDirection::frozenWaveSpeeds records that choice and
CellSpatialDirection::krylovLinear requires every reconstruction to be
smooth and each interior flux to be smooth or use this fixed rule.
The selector smoothness flag remains false at ties. Physical residuals,
line search and acceptance checks are unchanged. Rebuild C++ consumers
of the direction structs together with the native library.

The PR #47 direct tests used the same initial guess perturbation as above without
advancing the initial state. The strict JVP still rejects flat unperturbed MC stencils. Each run ends at 4 ms and checks cumulative closed inventory.

| Cells per vessel | Step (ms) | Steps | Max scaled residual | Max drift (mL) |
|---:|---:|---:|---:|---:|
| 3 | 0.25 | 16 | 7.31403e-11 | 9.99548e-15 |
| 5 | 0.50 | 8 | 9.12105e-11 | 5.73847e-15 |
| 8 | 0.50 | 8 | 1.38255e-12 | 1.31839e-15 |

The original 4–8 ms refinement comparison retains its shared start.
General limiter switching and spatial convergence remain open.

## Newton startup from the committed MC state

Both the direct trajectories and the shared refinement startup now use
the unmodified previous state. For an interior MC stencil with either
adjacent difference exactly zero, MC returns zero. The Newton operator
selects the zero slope derivative from the neighboring opposite-sign
region. Selection is independent for the limited area (or pressure) and
flow fields and depends only on the current primal iterate. The native
residual, line search and acceptance checks retain the full limiter.

MonolithicBE::solve uses newtonJvp for this fixed linear selection.
The strict jvp still rejects a flat stencil. The low-level directional
API defaults to its original behavior. In the selected mode a frozen
reconstruction reports smooth=false and directional=false because its
linear approximation can differ from the one-sided derivative. Each field must independently qualify for Krylov use. Legacy
reconstruction is unchanged. Rebuild native clients with the updated
evaluator signature and reconstruction result layout.

Each grid checks the coupled operator on u - 1.7 v and compares its
first converged state against the earlier seeded solve at the existing
2e-8 state-scale tolerance. Only the unseeded candidate is published.

| Cells | Steps | Max scaled residual | Max closed drift (mL) |
|---:|---:|---:|---:|
| 3 | 16 | 7.3140e-11 | 8.9616e-15 |
| 5 | 8 | 9.1208e-11 | 5.6274e-15 |
| 8 | 8 | 1.3788e-12 | 1.4259e-15 |

These local tests start with uniform states within each vessel and
distinct vessel pressures. They cover a specific bifurcation and leave
general switching and spatial convergence open.

## Nonzero MC switches in Newton

For same-sign nonzero differences L and R, the centered candidate
C = (L + R)/2 can tie an active one-sided bound at L:R = 1:3 or 3:1.
When C equals both the native increment and either bound exactly in
floating point, the Newton path takes the centered branch derivative
(dL + dR)/(2 dx). This choice is symmetric under reflection and depends
only on the base state. It is a generalized derivative. The strict
directional path still follows the perturbation at the kink and the
strict monolithic JVP rejects it. Near ties reported by the selector
without exact equality remain guarded. The plateau rule is unchanged.

The local check covers both signs, both orientations and opposite
middle-cell perturbations, using the two outer cells as an independent
gradient reference. It checks primal faces and nearby inexact ties.
On the 3, 5 and 8 cell bifurcations, each first step also starts from
two alternate flow guesses with exact binary differences. All six
alternate solves must satisfy the same full residual and scaled root
gates as the committed-state start. The coupled linearity probe checks
J(u - 1.7 v) against Ju - 1.7 Jv for each guess. Only the original
committed-state trajectory is published. These startup checks do not
establish convergence through arbitrary sequences of limiter switches.

## Optional single-step retry

`advanceMonolithicBE` starts each attempt at the last committed joint
state. It caps the requested step at maxDt and rejects requests below
minDt so it cannot step past a shorter requested interval. Newton or
GMRES iteration exhaustion halves the step down to minDt, with at most
maxRetries additional solves. Line search failure, configuration errors
and acceptance failures propagate directly. Every successful solve must
still pass the existing residual and inventory gates before publication.

The returned iteration counts describe the accepted solve. After at most
two Newton iterations without retries the next suggestion doubles, and
after six or more it halves. Otherwise the accepted size is retained.
Both limits apply to the suggestion. The caller must schedule the rest
of the interval and enforce accuracy restrictions. This work heuristic
does not estimate local truncation error.

The three-cell-per-vessel bifurcation uses a one-iteration Newton budget
to force retries from 1 ms. A separate fixed step at the accepted size
must reproduce the serialized network and 0D state exactly. Checks also
cover exhausted Newton and GMRES budgets, the lower bound, subsequent
growth and the upper cap.

## Componentwise local error control

Include `eoncardio1d/MonolithicAdaptiveBE.hpp` and call
`advanceAdaptiveMonolithicBE` with the same state, bindings and solver
scales as the work controller. Supply one positive absolute tolerance
(in each variable's own units) and one nonnegative relative tolerance per
entry of `MonolithicBE::previous()`, including the 0D ledger. The first
entries follow the cell layout, then the 0D model's unknown ordering.
The time tolerances are separate from nonlinear residual scaling.

On a smooth trajectory a full BE step has leading local error C h².
Two half steps have combined leading error C h² / 2. The estimator for
the full step is therefore twice the absolute difference. Each component
is divided by atol + rtol × max(|start|, |full|). The maximum ratio must
be at most one. The returned limiting index is zero-based. The suggested
factor is 0.9 / sqrt(ratio), limited to [0.2, 2] with two for zero error.
No immediate growth follows a retry. Iteration exhaustion and accuracy
rejections share the retry budget. The bounds constrain the published
step and allow smaller internal half steps.

Both half steps run on a private copy. Only the full step publishes a
joint state and port record through the existing acceptance gates.
Iteration counts cover that full solve only. Allow for three solves per
completed attempt. Use deterministic, side-effect-free model callbacks.
The caller remains responsible for aligning steps to known events.
The estimate assumes smooth data and does not bound global error.

The native bifurcation test reconstructs the component ratios from
separate fixed-step runs, checks exact checkpoint identity and measures
local order on halving. It exercises a 0D storage-controlled step at
nonzero time and checks that invalid tolerances, a retry limit and a
minimum-step failure preserve the original state.

## Continuous integration and scheduled stops

Call `integrateAdaptiveMonolithicBE` with an increasing vector of future
absolute times in seconds. Include the final time as the last entry.
Merge output times, cycle boundaries and known waveform knots before
calling. The driver validates the entire schedule before advancing.
It does not discover events or resolve discontinuities automatically.

The observer receives each accepted result and a flag for a scheduled
endpoint. Read the live domains for output only. A thrown observer
exception leaves that step committed. A solve failure leaves earlier
steps committed. The driver keeps summaries rather than a full trajectory.
The retry totals cover accepted steps and distinguish accuracy rejections
from iteration exhaustion. The reported peak covers accepted ratios only.

A scheduled remainder shorter than minDt can be attempted at its exact
length with all accuracy and conservation checks enabled. No further
shrinkage is allowed on that remainder. The next proposal returns to the
ordinary bounds. Very close stops may fail the representable midpoint
check or nonlinear solve. The regression covers a 0.5 µs gap with a 1 µs
nominal floor and a 5 ns gap with a 10 ns floor. No interpolation or time relabeling is used.

When stopsReached is smaller than the schedule size, the accepted-step
budget paused the run. Save the 1D checkpoint, 0D state and run.nextDt,
then resume with the unconsumed suffix of the schedule and unchanged
model and controls. The bifurcation regression pauses inside an interval,
restores a fresh network and compares the remaining times, final checkpoint
and 0D values exactly. It independently tracks total cell and storage
volume minus the external ledger at every accepted step. It also injects
a model failure after the first stop to verify joint state retention.

## Recovery at floating-point resolution

At 41 µs the original 5 ns step stalled with scaled storage residuals
near 1.15e-9. A Newton correction of about 5.7e-16 mL cannot change
a volume near 30 mL with binary64 spacing 3.55e-15 mL. After failed
backtracking, the adaptive driver checks for a nonzero correction that
rounds away in a differential 0D component attaining the largest scaled
residual. It retries the same step once in translated coordinates.
This sets usedIncrements and does not consume the step reduction budget.
Unrelated line search failures still propagate.

In ZeroDCoordinates::differentialIncrements mode the solver vector stores
delta z for differential 0D unknowns, absolute algebraic variables and
absolute cell fields. Use previous() for the initial guess and pass the
solver vector directly to accept(). Use physicalState() to export values.
The derivative uses delta z / dt. The model receives the physical state
and this derivative for both residual and Jacobian evaluations. Translation
leaves direction vectors unchanged. The volume audit and step doubling
compare physical states. Fixed-step solves default to absolute coordinates.

The residual gate is evaluated before rounding away the increment. The
test perturbs storage by a quarter of one volume spacing without changing
the rounded state and requires rejection. The checkpoint stores ordinary
double values, so reconstructing a derivative from consecutive checkpoints
can lose information at short intervals. This does not guarantee accuracy
for arbitrarily small steps or long sequences of sub-resolution changes.
