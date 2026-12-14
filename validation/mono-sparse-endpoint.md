# MONO-09h: sparse endpoint condensation and junction Schur

New opt-in MonolithicPreconditioner::junctionSparseSchur. Existing cell,
vessel, vesselSchur and bounded dense junctionSchur remain available;
cellJacobi remains the default. The physical residual, exact JVP and
nonlinear acceptance criteria are unchanged.

The same sparse off-vessel correction E=UV is used. For each injected
endpoint equation, U is supported on one vessel. Instead of applying
the global block-diagonal inverse to every column, assemble
S=I+V T^-1 U using only the restricted vessel factor and the relevant
sparse columns. The existing global and new local solves share the
same triangular kernel and immutable factors.

The reduced matrix is sparse. Structural reverse Cuthill-McKee
permutation, row equilibration and deterministic partial row pivoting
precede sparse LU. Column incidence lists avoid scanning all rows at
each pivot. Input/factor entry counts are budgeted (default 2,000,000);
singular or nonfinite pivots and budget violations fail rather than
silently changing the preconditioner. The budget applies to reduced
matrix and factor storage, not total process RSS. Fill depends on the
graph and pivoting; no unconditional linear-complexity claim. The
previous natural-order prototype produced excessive fill for the
manufactured branching tree; structural reordering is now enabled for
the endpoint correction. No dense full-network or N-by-rank cache.

Actual local GCC 14.2 strict C++20 O2 (-Wall -Wextra -Werror,
-fno-fast-math -ffp-contract=off) and separate O1 ASan/UBSan runs passed
72 sparse LU and 36 manufactured correction solves, 15 rejection tests,
three bitwise local/global restriction checks, and owned-factor sparse
vs dense comparison. Maximum relative solution/residual/dense-comparison
errors: 6.66207563683e-16 / 7.47499547601e-16 / 2.83902291265e-16.
513 manufactured vessels: chain 2048 endpoint rows, 13304 stored LU
entries; branching tree 1536 rows, 10316 stored entries. Setup uses
exactly one local solve per affected row and zero global basis solves.
Exact tested Git blobs:
SparseEndpointLU.hpp 3c090f139fedcdd81d03b70f47c4b1a0e746c92e;
SparseJunctionCorrection.hpp f89b1880035fcd119bbc01c40399aac3aa591919;
VesselBlockPreconditioner.hpp da88fd50752e7ffdccef8d623465a2f63a9716e8;
sparse_junction_correction.cpp 54abf3e0096f4496f1a037cc93820373ac296cbd;
NetworkResidual.hpp 1a7196ee274a21e741952db0dba12b0deeecc450;
CoupledSchur.hpp 84db74c2379d2db91c2e437fbed1e4459b47c251;
JunctionCorrection.hpp 5fb5e7cac53728167c8ba6f8306e23cdd71312c6.

Native qualification covers actual 2/8/66/130-vessel chains,
five cells per vessel, frozen coupled JVP at 0.5 and 2 times committed
CFL, eight GMRES solves, true residual and known correction gates,
four small dense/sparse comparisons, endpoint counts 4*(vessels-1)
and exact source checkpoints. The native one-cell nonlinear
same-root/transaction test also covers the new PC choice. These are linear
tests beyond the old dense endpoint limit, not proof of nonlinear
time stability or a measured large-network acceleration. Native builds
and numerical receipts are produced for both Serial and OpenMP by
[the sparse endpoint workflow](../.github/workflows/sparse-endpoint.yml).
See [PR #42](https://github.com/saitoasukakawaii/EONCardio1D/pull/42)
for the current run status and numerical results.

## Qualification failure and conservative tangent repair

The original native run passed both 2- and 8-vessel cases, then failed
on the 66-vessel case with `junction tangent mass balance failed`.
The failure occurred in the exact network JVP, before the sparse
qualification could finish. In the junction derivative, the common
head direction was rounded to double before subtracting it from each
incoming direction. Nearly equal incoming directions could therefore
leave a roundoff mass defect large relative to the tiny flow derivative.

For positive admittances `a_j`, incoming head directions `b_j` and
`W = sum(a_j)`, the same constrained derivative is evaluated as

```
dq_j = sum_{k != j} (a_j * a_k / W) * (b_j - b_k).
```

Each pair contributes equal and opposite flow increments. This avoids
subtracting a rounded common head and gives exactly zero pair flow for
equal incoming directions. The common head derivative is still the
admittance-weighted mean. Physical residuals, nonlinear root acceptance,
GMRES tolerances, and the existing mass-audit threshold are unchanged.
The focused junction test adds common and nearly common directions for
degrees 2, 3 and 4, with independent constrained-system and head-relation
checks; it is included in the sparse workflow and source-hash receipt.

An independent CI installation failure came from an unrelated runner
package repository returning HTTP 403. The affected vessel-block and
main native workflows now install their required packages using only
the official Ubuntu sources, with package signature checking retained.
