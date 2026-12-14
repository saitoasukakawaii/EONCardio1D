# LITVAL-01: author data intake and independent native 0D–1D verification

Baseline Cardio1D faf3264cab4d12b516046b6073901d193587d30c; native Cardio0D 10bfa63e4a83815778741d47706a3d4dd6396e67. Changes are isolated from concurrent adaptive LTS and Eigen removal PRs; no numerical production kernel or previous accepted evidence is modified.

## Published reference acquisition
Boileau et al. (2015), DOI 10.1002/cnm.2732, author dataset DOI 10.6084/m9.figshare.1586944.v1 (CC0). Publisher catalog: https://wiley.figshare.com/articles/dataset/A_benchmark_study_of_numerical_schemes_for_one_dimensional_arterial_blood_flow_modelling/1586944 .

Run python3 validation/literature/fetch_boileau.py NEW_DIRECTORY. The tool stores versioned metadata, checks file size and publisher MD5, calculates SHA-256, and inventories ZIP members without automatically extracting or assigning physical meaning. The remote download job must succeed before mapping original inputs, units, measurement sites and reference traces. Do not substitute the supplied UTA MAT file or the 77-vessel ADAN-labelled network for an authenticated author dataset.

## Manufactured coupled transient (new, not a paper reproduction)
Motivated by Kroon et al. (2012), DOI 10.1155/2012/156094, which treats distributed and lumped vascular elements together. Two compliant reservoirs (each 2e-10 m3/Pa) connect by a 0.1 m elastic vessel and a resistance of 2e8 Pa s/m3 at each end. Starting at rest with 10 kPa tube pressure, the reservoir pressures are displaced by +/-20 Pa. Both actual EON kernels advance via the existing BE bridge; no prescribed native flux is used. The independent Python code solves the small-amplitude acoustic equations using two discretizations: a Courant-one characteristic propagation reference with split viscous friction and trapezoidal reservoir updates, and a staggered-grid DOP853 diagnostic. Neither calls an EON production kernel. Midpoint pressure is symmetry constrained; the quarter-length observation is also retained.

With pressure perturbation p and w=Z*Q, c=sqrt(beta/(2*rho)), Z=rho*c/A0, the equations are p_t=-c*w_x and w_t=-c*p_x-d*w, d=8*pi*mu/(rho*A0). Positive axial Q leaves the left reservoir and enters the right. At the proximal and distal faces p_face=p_left-R*Q and p_face=p_right+R*Q, respectively. Reservoir derivatives are -Q_left/C and +Q_right/C. Finite amplitude and discretization differences remain; this is not an exact nonlinear solution.

Predeclared engineering gates (not thresholds from either paper): normalized RMS over 201 common samples per channel (20 Pa normalization; Q scaled by Z), independent 200/400-cell worst channel <=1%, native 80-cell <=5%, fine error no greater than coarse and no more than 0.2 percentage points above mid, native total volume drift <=1e-13 m3, initial conditions and 0D storage checked independently. No phase alignment fit. A failed gate must remain failed; the workflow preserves evidence.

The first staggered-grid local calculation failed the 1% gate (midpoint scaled-flow normalized RMS 3.76735% between 200 and 400 cells); it is explicitly retained as a diagnostic and not presented as an accepted reference. The separate characteristic calculation resolves the abrupt wavefront without dispersive staggered-grid propagation. In a local equivalent calculation, the 200/400 normalized RMS differences were 0.008395% (each reservoir pressure), 0.002350% (quarter-length pressure), 0% (symmetry midpoint pressure), and 0.010067% (midpoint scaled flow); the characteristic inventory residual was 1.04e-25 m3. The 1% reference and 5% native gates remain unchanged. This verifies reference resolution only, not the native calculation. The two independently discretized reference curves are preserved for review.

The native serial targets are separate from existing CTests. Example:
    cmake -S validation/literature -B build-literature -DCMAKE_BUILD_TYPE=Release -DEONCARDIO0D_SOURCE_DIR=/absolute/path/to/pinned/EONCardio0D
    cmake --build build-literature --target literature-linear-closed-loop --parallel 2
    mkdir evidence
    for n in 20 40 80; do build-literature/literature-linear-closed-loop "$n" "evidence/native-$n.csv"; done
    python3 validation/literature/audit_linear_closed_loop.py evidence

## Evidence status at implementation
The local independent reference-resolution calculation is attested above; the native runs, native-to-reference comparison and archive download are not yet attested. CI receipts are required. No paper waveform is claimed reproduced by this implementation. Next map official Boileau inputs/outputs and compare P/Q/A at original observation sites; then qualify Kroon 60-artery and Mynard & Smolich 2015 (DOI 10.1007/s10439-015-1313-8, with 2016 erratum) using original topology and parameter provenance, not this simplified circuit. Reuse previous accepted results by exact evidence hash instead of rerunning them.
