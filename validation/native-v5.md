# COUPLE1D v5 — native dependency and closed-loop qualification

This is a local full-source build receipt, not a claim that the preview branch alone builds the original network. The original input archive has not yet been imported in full to GitHub. The complete local source bundle includes the changes in this preview.

## Dependencies

- FFTW 3.3.11: https://www.fftw.org/fftw-3.3.11.tar.gz
- SHA-256: 5630c24cdeb33b131612f7eb4b1a9934234754f9f388ff8617458d0be6f239a1
- yaml-cpp: f7320141120f720aecc4c32be25586e7da9eb978 (0.8.0)
- Eigen 3.4.0
- EONCardio0D numerical sources: 01d285332ca03dda19558f3aeb7b230e3ce13f57
- GNU C++/Fortran 14.2.0, strict FP, OpenMP OFF and ON (2 threads).

The GitHub dependency-qualification run 49111835870 succeeded with actual FFTW Fortran and yaml-cpp C++ consumers. The local full native build used FFTW built via the release's Autotools configuration, not its stale CMake version metadata.

## Native local qualification

Both serial and OpenMP builds compiled the original 1D solver, SmallTree Fortran module, adapter, and actual upstream 0D numerical sources. Native CTests optimization, vein-law, and coupling-network all passed in each build. The native synthetic four-chamber arterial/venous closed loop ran two cycles (1.6 s), 4058 accepted macro steps and 12173 substeps, with zero rejected attempts. The separately implemented Python audit reproduced the results from exported raw CSV, without invoking either numerical kernel.

Both CSVs had SHA-256 209a72ffdee4293acda062e9f62290af43dabf518db93d2fe1503ea9fab4c0a4. See native-v5-audit.json. This is not a published physiological parameter set or a periodic steady-state demonstration. Parallel performance, full literature validation, RK4 external ports, and 3D/FSI integration remain separate qualification tasks.

The native-root-v5.patch applies to the v4 complete-source root CMakeLists.txt (blob 5c9a1d7); the updated dependency modules and test files are also in the preview. The raw CSV and build logs remain with the local validation deliverable.
