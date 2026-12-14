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


## LITVAL-02–16 continuation
See [qualification-matrix.json](qualification-matrix.json) for the exact independent acceptance gates. Do not equate software support with numerical qualification or author-data reproduction.

- Published benchmarks: literature-published-network takes a normalized YAML network, a separately audited SI inlet file, exact terminal-load initial values, and named interior observation sites in metres. Its output records all cycles including phase zero. It intentionally rejects endpoint extrapolation and unavailable viscoelastic static pressure diagnostics. Use split_cycle.py to extract one complete cycle. The compare_author.py manifest binds the archive receipt, original member, simulation data, units, flow signs, physical observation location, phase origin, and input-equivalence evidence with hashes. Text arrays and non-HDF5 MAT arrays are supported. Tests use synthetic arithmetic; author mappings are still absent. The Figshare archive is publicly listed under CC0; no actual archive bytes were retrieved locally.
- LITVAL-09: the standalone production terminal_frequency.cpp and independent audit compare 0.5, 2 and 10 Hz at 32/64/128 steps per cycle with the exact continuous RCR impedance. The copied production header and driver were compiled locally with g++ -std=c++20 -O2 -fno-fast-math -ffp-contract=off. All nine local computations completed; see local-terminal-frequency-receipt.json. The observed second-order harmonic error is for the isolated terminal with midpoint held-flow sampling, not the full coupled network. harmonic_network.cpp additionally compares a single vessel and an asymmetric Y against an independent linear continuum transfer matrix at 2 and 5 Hz with 20/40/80 cells per vessel (12 new trajectories). It requires two consecutive cycle comparisons, 5% reference-normalized RMS at the fine grid, volume balance and non-worsening coarse/fine agreement. These native-network runs are not locally attested.
- LITVAL-12–15: prepare_coupled_cases.py derives five explicitly synthetic configurations from pinned EONCardio0D examples/mynard.yaml. The branched arterial, arterial-venous and systemic-pulmonary cases use actual production solvers; the high-resistance and stiff-artery cases change one parameter class by 25%. These are not a reconstruction of the Mynard 2015 original anatomy, nor patient disease validation. configured_closed_loop.cpp exports per-step signed interface volumes/work plus all phase-sampled 0D states and 1D cell areas/flows/history. audit_configured_loop.py reconstructs volume from geometry and cell areas, verifies exchange, and independently checks two consecutive phase-matched cycles. PR CI runs one-cycle smoke cases; the workflow-dispatch full_closed_loop input requires periodic convergence, with 80-cycle cap. A smoke pass does not close a periodic gate.
- LITVAL-08: Reymond 2009, DOI 10.1152/ajpheart.00037.2009, includes Witzig-Womersley wall shear and a nonlinear viscoelastic wall law. These cannot be silently replaced with the elastic Poiseuille benchmark implementation. LITVAL-11: Kroon 2012, DOI 10.1155/2012/156094, needs the original 60-vessel geometry, Mulder parameters and pressure-dependent compliance/friction mapping. LITVAL-14: Mynard 2015 plus DOI 10.1007/s10439-016-1564-z requires original distributed systemic, venous, pulmonary, coronary, cerebral and portal vessel mapping, constitutive equations and source waveforms. No guessed replacement data are accepted.
- LITVAL-16: cross-repository CI builds the actual PR revision with Cardio0D 10bfa63e4a83815778741d47706a3d4dd6396e67 and CardioCoupling 8db67296f5ca6df04f03945f4f42b12578dcfa86 and runs the existing adapter/closed-loop interface tests for this new version combination. check_release.py checks per-gate reviewer receipts and artifact digests for all 16 stages. It is a fail-closed checklist, not proof that the supplied reviewer judgment is correct. Missing or failed evidence blocks release. Historical validated runs may be reused only after reviewing relevance and binding their original provenance; do not rerun unchanged long cases solely to refresh a report.

### Reproduce new isolated RCR test
    g++ -std=c++20 -O2 -fno-fast-math -ffp-contract=off -Iinclude validation/literature/terminal_frequency.cpp -o terminal-frequency
    ./terminal-frequency terminal.csv
    python3 validation/literature/audit_terminal_frequency.py terminal.csv terminal-audit.json

### Build new full-network drivers
    cmake -S validation/literature -B build-literature -DCMAKE_BUILD_TYPE=Release -DEONCARDIO0D_SOURCE_DIR=/absolute/path/to/pinned/EONCardio0D
    cmake --build build-literature --target literature-harmonic-network literature-configured-closed-loop literature-published-network --parallel 2

Do not merge this PR as a fully qualified literature release. Full native builds and CI are pending; raw author input mapping and original-paper waveforms are still blocking publication-specific closure.

## Source upload and independent references

See [UPLOADS.md](UPLOADS.md) for exact missing original data, DOI links, offline archive intake and local verification (10 new independent tests passed). `kroon_reference.py` is not integrated into the production solver. `spatial_metrics.py` supports the single-pulse spatial comparison after source mapping. No published waveform closure is claimed.
