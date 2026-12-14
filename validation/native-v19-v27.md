# v19–27 increment: evidence gate and native multirate groundwork

Base: merged v18. No archived trajectory is regenerated. This change adds
implementation and targeted tests; it does not by itself establish CI success
or new physiological qualification.

| Stage | Delivered in this increment | Remaining |
|---|---|---|
| v19 | Read-only historical audit against published v14 audit digest, raw/log hashes, case/reference identity and independent inventories | Supply authentic archived files, including the actual budget CFL profile |
| v20 | ADAN readiness and worst-channel check using v19 and existing v15–18 tools | Generate one genuinely new grid and execute/audit; 1% gate remains open |
| v21 | Affine pressure sampled at common LTS microtick midpoints | Second-order local predictor/interface convergence |
| v22 | Existing stateless check valves at shared LTS ticks, equal axial mass flux, loss ledger and local face CFL checks | Dynamic leaflet state, switching/event accuracy and long validation |
| v23 | Explicit capability query; viscoelastic LTS remains rejected | Derive and verify history/diffusion update and coupling |
| v24 | Opt-in implicit constant-flux BE 0D–1D LTS view using existing two-phase commit and pressure/volume checks | Higher-order multirate, arbitrary 0D waveforms and large network qualification |
| v25 | Non-mutating held-command step-doubling indicator and bounded step suggestion | Accepted-step controller and coupled/load-aware error estimator |
| v26 | Precomputed vessel strides outside microtick loops | Controlled scalability, scheduling and runtime benchmark |
| v27 | New short synthetic native 0D–1D LTS transient test | Physiological full circulation, published data and long-period qualification |

Read-only archive validation (from repository root; the profile must match
the actual v14 3068-cell budget grid, not the v13 original grid):

    python tests/audit_archived_budget.py adan V14_AUDIT.json \
      ADAN_BUDGET.csv ADAN_BUDGET_CFL.csv ADAN_SYNC_2MM.csv

The same-stem baseline log and exit code are mandatory. If missing, stop;
do not repeat a historical accepted simulation to fabricate a receipt.
The v14 audit SHA-256 is the one recorded in native-v14.md. The profile is
structurally checked but its historical origin is not established by v14.
If the case already passes the 1% comparison, do not plan another run.
For an unqualified case follow native-v15.md and native-v17.md, using the
shared v18 run registry. No change to acceptance tolerances is made.

The affine pressure mode retains frozen local Hancock predictors. Midpoint
sampling of the prescribed pressure does not make the method second order.
Stateless valves have no leaflet/history DOF; they are never added to the
stateless ordinary-junction reuse cache. All face CFL and conservation checks
remain active. LocalTimeClosedLoopView is an explicit opt-in wrapper and
rejects viscoelastic networks. The synchronous default is unchanged.
LocalTimeError.hpp evaluates cloned networks and never accepts a trial on
the original object. Its scaled difference is not an error bound.
