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

Native qualification is pending: actual 2/8/66/130-vessel chains,
five cells per vessel, frozen coupled JVP at 0.5 and 2 times committed
CFL, eight GMRES solves, true residual and known correction gates,
four small dense/sparse comparisons, endpoint counts 4*(vessels-1)
and exact source checkpoints. Also extend native one-cell nonlinear
same-root/transaction test for the new PC choice. These are linear
tests beyond the old dense endpoint limit, not proof of nonlinear
time stability or a measured large-network acceleration. Local
container lacks the full native yaml-cpp/FFTW development dependencies.
