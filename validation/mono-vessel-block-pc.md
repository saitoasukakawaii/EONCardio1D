# MONO-09b: frozen per-vessel block tridiagonal preconditioner

Experimental, stacked on MONO-08–11. The existing cell-block Jacobi is
still the default. Select MonolithicPreconditioner::vesselTridiagonal
in MonolithicBE::solve to use the new path.

Per vessel, freeze the cell physical-flux Jacobian and Rusanov face
speed max(|u|+c). Approximate I-dt*dL/dU using first-order neighbor
blocks, local momentum friction and fixed boundary ghost directions.
Scale each vessel's flow by its maximum characteristic speed. Factor
the resulting 2x2 block-tridiagonal system once per Newton iteration,
then apply the factors to repeated right-hand sides in O(number of
cells) storage and arithmetic. Reject bad pivots and invalid input.
No cross-vessel or 0D Schur correction yet. The actual JVP still contains
the original HLL/MUSCL, junction, geometry and terminal directions.
The small 0D dense block uses the previous inverse path.

Local strict GCC C++20 execution and ASan+UBSan execution both passed:
720 manufactured solves across 240 frozen systems, three right-hand
sides each, three vessels, 1–257 cells in the longest vessel, speed scales
0.03–300 m/s, multiple dt/dx and flow signs. Independent physical-space
frozen flux application, factor replay and 9 invalid-input rejection
cases. Max relative solution error 4.77860347781e-14; max relative
operator residual error 3.51765781368e-11. These verify the approximate
operator inverse, not full-network Newton convergence or acceleration.
Exact tested blobs: VesselBlockPreconditioner.hpp aec67e4a8f64fabcb13f54d0e9ad3d5e4c3aab47,
vessel_block_preconditioner.cpp 4c1b39410485280699735d3703b0c1befb077058,
NetworkResidual.hpp 1a7196ee274a21e741952db0dba12b0deeecc450.

Native Serial/OpenMP monolithic comparison and CI are pending. The
native comparison checks the two preconditioners converge to the same
root; it does not assert a reduction in iterations. Before production
release, verify actual multi-vessel performance and large network
conditioning, implement the 0D–1D Schur correction and cached 0D
factorization, and complete parent qualification gates.
