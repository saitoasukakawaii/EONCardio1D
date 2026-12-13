# COUPLE1D-18/22/24 — v9 loaded arterial networks

## New numerical paths

- `TerminalLoad.hpp`: analytic R/RCR capacitor evolution for a **held**
  flow over one step, including signed distal volume, change of inventory,
  averaged proximal pressure and exact local derivative. With tau=Rd*C,
  x=h/tau, g=1-(1-exp(-x))/x, pcbar=pc+g*(pout+Rd*q-pc),
  pbar=pcbar+Rp*q. Use `expm1` and a small-x series; preserve reverse flow.
- `LoadedNetwork.hpp`: single-inlet finite-volume network with multiple
  R/RCR terminal loads. For each CFL-limited single step the reconstructed
  interior state is fixed, so the external characteristic response is
  locally diagonal. Newton uses dP1D/dQ - (Rp+Rd*g), verifies the actual
  pressure residual and integrated volume, and commits only after replay.
  The native derivative is checked independently by centered differences.
  It is not the global Jacobian of a multi-substep network.
- Explicit optional arterial `Pinit` initializes area from pressure on the
  positive elastic tube-law branch. Omission retains the old diastolic-area
  initialization. Incompatible testCase overrides and invalid branches fail.
- The earlier v8 Fortran link fix exports compiler-discovered runtime
  dependencies for C++-only parent projects; a local real downstream
  `CoupledNetwork` consumer linked and ran successfully. Cross-repository
  GitHub CI must still be read for the specific remote revision.

## Source and setup

Boileau et al. (2015), DOI https://doi.org/10.1002/cnm.2732, sections
4.2–4.4, Tables III, V, VII, give the CCA, upper thoracic aorta and symmetric
iliac bifurcation with RCR loads. The supplied original repository already
contains matching nominal geometries/materials/load parameters and periodic
inflow files. The benchmark runner uses these files without editing them,
chooses uniform target spacing 4 mm or 2 mm, uses the opt-in MC limiter,
sets zero gauge initial pressure and zero initial flow, and integrates until
10 (CCA) or 16 (UTA/iliac) cycles. Load capacitor initial pressure is the
specified reservoir pressure. All time and volume calculations use SI.

The official supplementary archive DOI https://doi.org/10.6084/m9.figshare.1586944
could not be obtained in the current local runtime. Inflow provenance and
full author-waveform equivalence have not been authenticated. The original
MAT history file is an independent **supplied** reference, not represented
as an authenticated official paper or 3D simulation dataset.

## Local qualification (GNU C++/Fortran 14.2, strict FP, pinned dependencies)

Six full runs completed with zero retries. Independent audit of 200 samples
per cycle recomputes storage from the original geometry, signed inlet and
outlet inventories, phase continuity and final two-cycle differences.

| Case | Cycles | Fine steps | Max periodic relative Linf (sampled channels) | Max coarse/fine relative L2 | Fine sampled mass error (m3) |
|---|---:|---:|---:|---:|---:|
| CCA | 10 | 64808 | 6.9634e-9 | 4.2714e-4 | 2.7105e-20 |
| UTA | 16 | 70258 | 7.9892e-5 | 1.5107e-3 | 2.3852e-18 |
| Iliac | 16 | 111020 | 4.2601e-4 | 1.6882e-3 | 7.3297e-16 |

Final-cycle symmetry in the iliac branches: max pressure difference
5.09e-11 Pa; max flow difference 8.87e-19 m3/s. All runs satisfy a 1e-5 Pa
terminal pressure residual. Two grids show agreement, not an observed
formal order. Periodic convergence here is of the exported midpoint and
load channels, not the complete cell-by-cell state.

UTA supplied `input/uta_xiao2014/history_files_data.mat`: 1000 Hz, midpoint
row at 0.120686 m. Align using the stored `start_sample` difference of 24
samples relative to the inlet (not a fitted shift). The supplied inflow
file differs from the MAT inlet by relative L2 1.155%, peak-normalized RMS
0.466%. Fine-run midpoint comparisons: P pointwise relative RMS 0.190%,
Q peak-normalized RMS 0.490%, A peak-normalized RMS 0.0733%; relative L2
0.183%, 1.223%, 0.0827%. Unshifted relative L2 is also recorded to expose
the phase convention. No claim about author-data or 3D reproduction.

Targeted serial/OpenMP CTest: 5/5 each (terminal, native network, three
benchmark smoke cases). Serial and 2-thread OpenMP one-cycle CSVs are
byte-identical for all three cases. This is a correctness result, not a
speedup measurement. The large six-run sweep is not part of automatic CI.

## Reproduction

```
for dx in 0.004 0.002; do
  suffix=${dx#0.}
  build/boileau-loaded-network input/cca/cca.yaml "$dx" 10 "cca-$suffix.csv"
  build/boileau-loaded-network input/uta_xiao2014/uta.yaml "$dx" 16 "uta-$suffix.csv"
  build/boileau-loaded-network input/ibif/ibif.yaml "$dx" 16 "ibif-$suffix.csv"
done
python tests/audit_boileau_loaded.py .
```

The Python audit uses numpy, PyYAML and h5py. See `native-v9-loaded-audit.json`.
Remaining: official source data and 37-/56-artery benchmark qualification,
Mynard distributed physiological network, high-order full-system accuracy,
3D/FSI actual backend. No further previously accepted baseline runs claimed.
