# MONO-09j: packed sparse endpoint factors

The MONO-09i branching benchmark observed that a sparse junction Schur
correction reduced Krylov iterations but its setup/application cost did
not beat the vessel tridiagonal PC. This increment targets the endpoint
LU application, not the physical residual, JVP, PC defaults, or tolerance.

During elimination, ordered row maps and active-column incidence sets
retain the existing pivot selection, row equilibration, RCM ordering and
fill checks. Immediately after a pivot's trailing update, its row is
immutable: pack it in ascending column order and release its map nodes.
The logical fill counter includes both packed and active entries. The
stored factor uses contiguous column/value arrays, row offsets, cached
diagonal positions, pivot-order original RHS indices and row scales.
Forward/back substitution now traverses packed ranges without tree
lookups, in the exact previous arithmetic order. No drop tolerance,
regularization, new solver option or mutable solve scratch is introduced.
The logical entry budget is unchanged; it is not a process RSS cap.

## Focused local experiment

GCC 14.2, C++20, O2, strict FP (-fno-fast-math -ffp-contract=off),
-Wall -Wextra -Werror. A standalone endpoint-only harness used the
previous implementation (exact Git blob
3c090f139fedcdd81d03b70f47c4b1a0e746c92e, class renamed for side-by-side
comparison) and the new header (Git blob
ea4921b27cf22ff4b77e0d7f39fcfcea5d3f0d75), with the same SchurEntry and
vector-validation definitions as the production dependency.
146 known-solution solves (both ordering modes, reversed equation rows,
six sizes through 1024, four coefficient variants, three RHSs; plus
disconnected components) gave exact equality to the prior implementation
and identical factor-entry counts. Maximum relative error was
6.66207563683e-16. The fill-budget rejection was retained, and separate
ASan/UBSan execution passed the same 146 comparisons. This is not a
full native integration run.

A single local 4096-row diagonally dominant banded system with 21837
factor entries, 300 repeated applications per measurement, five
alternating-order measurements (milliseconds):

| Map factor | Packed factor |
|---:|---:|
| 42.515270 | 18.349551 |
| 32.059726 | 16.851101 |
| 31.153797 | 17.673667 |
| 39.111095 | 16.397510 |
| 35.806583 | 16.900857 |

Median 35.806583 versus 16.900857 ms, approximately 2.12x for this
endpoint-only microbenchmark. Timings are observations, not acceptance
criteria, setup-time comparisons, or evidence of end-to-end speedup.

## Repository qualification

The existing sparse-junction-correction CTest now additionally exercises
RCM on the known-solution systems, disconnected graphs, explicit zero
entries, input-order replay and invalid RHSs. Existing fill-budget,
singularity and vessel-correction gates remain unchanged. The existing
native sparse and branching CI workflows cover the production integration
on Serial and OpenMP builds; see current PR checks and raw receipts.
