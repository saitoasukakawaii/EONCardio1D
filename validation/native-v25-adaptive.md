# v25 increment: transactional error-controlled LTS acceptance

This extends the merged v19–27 groundwork. The old estimateLocalError API
remains read-only. New held-command and prescribed-inlet R/RCR controllers:

- advanceLocalErrorControlled
- advanceLoadedLocalErrorControlled

A private cloned network evaluates two half windows. The original performs
one full trial and exposes explicit copied trial fields; its committed time,
inventory and diagnostics remain separate. Compare cell A/Q and each port's
integrated volume. For R/RCR also compare endpoint capacitor pressure, last
outlet flow and the integrated distal transfer. Every component uses
|a-b|/(absolute + relative*max(|a|,|b|)), with SI absolute scales. A volume
scale uses the flow absolute scale times the window duration. The maximum
scaled difference must be <= 1. The exact already-evaluated full trial is
committed once; no third full trajectory is replayed. On failure, roll back
the full trial and do not change any original outlet state. RetryPolicy
bounds geometric reductions and exhaustion. The returned acceptedDt is the
actual advanced interval; suggestedDt is a separate advisory heuristic.

The full path is accepted, not the fine path or a Richardson extrapolation.
The controller is opt-in, adds diagnostic work and cloning cost, and does not
claim second-order convergence or guaranteed global error bounds. It assumes
held commands/input on the attempted window, not a variable forcing
waveform. Generic coupled 0D error control, viscoelastic LTS, dynamic valves
and long-case qualification remain open. Existing synchronous and fixed LTS
paths are unchanged. Tests exercise explicit trial sampling, strict rejection
and rollback, actual full-path acceptance, tick-budget retries, and R/RCR
state isolation plus publication equivalence. No previous long trajectory
is regenerated and ADAN's 1% gate is still open.
