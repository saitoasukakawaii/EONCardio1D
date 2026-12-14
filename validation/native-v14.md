# COUPLE1D-20/22: exact node reuse and long LTS mesh qualification

Base: PR #9's aligned commit `4e4f2a3c44a788c21b7f679777b3f68490563516`, preserving main `67688c040c6bc49f8e18bd35295e7206adc603ca` (native cell positions and elastic static pressure fields). The node cache is opt-in (`solver.couplingReuseLocalJunctions: true`, runner `--reuse-junctions`). The original frozen predictor, temporal scheme and default path are unchanged. Only stateless ordinary/resistive junctions can reuse results, keyed by exact bits of both reconstructed inputs and the already-audited face outputs. Cache lifetime is one trial. Each microtick still audits all junctions, checks CFL and integrates actual mass/momentum flux; dynamic R/RCR and external conditions are never cached. No second-order LTS or dynamic valve/viscoelastic LTS claim.

## Local native evidence

GNU C++/Fortran, Eigen 3.4, pinned FFTW 3.3.11 and yaml-cpp 0.8.0, Release strict FP, OpenMP build with two threads. Targeted CTest `coupling-balanced-taper` and `coupling-lts-reuse`: 2/2 pass. The new cache test compares 160 windows of real arterial and collapsed-venous networks, ordinary and resistive internal nodes, R/RCR loads, both serial and two-thread updates. All exported committed fields, port integrals, load states and schedules match the uncached path exactly. Failure rollback, replay and single-tick cache reset are checked. The two configurations reuse 464/956 and 467/956 internal evaluations, respectively.

At the original 4 mm mesh, the new one-cycle trajectories are byte-identical to archived v13. No old reference calculation was repeated.

| Case | Solves | Reuses | SHA-256 of new and archived CSV |
|---|---:|---:|---|
| Matthys 37 | 118798 | 82802 | 079c7e40087ee7e72960d33fb8ae715def4eac225d736118dfd355f1e0db5aad |
| ADAN 77 | 379941 | 350401 | 18e350e515fadbb24946d29c19964786a7a8fcdb66375dec26cd1d78e321c6bc |

## Long LTS qualification

Four new runs (original 4 mm and v13 budget plans) use strict/balanced/direct/loaded LTS factor 2 and node reuse; original input, initial pressures and phase sampling are retained. All four finish without retries and independently pass 1e-14 m3 inventory and two consecutive 1e-3 sampled periodicity comparisons. This does not prove convergence of unobserved full fields.

| Case | Mesh | Cells | Cycles | Macro steps | Microticks | Max independent mass m3 | Last sampled periodic error | Node solves | Reuses |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Matthys | base | 1325 | 24 | 61651 | 234451 | 1.00126e-16 | 1.75676e-5 | 3193989 | 1729482 |
| Matthys | budget | 1422 | 24 | 61650 | 234450 | 9.53556e-17 | 4.53995e-5 | 3539328 | 1384122 |
| ADAN | base | 2284 | 16 | 64885 | 255507 | 6.48421e-17 | 1.68261e-5 | 6169068 | 5584254 |
| ADAN | budget | 3068 | 16 | 64885 | 255511 | 7.04349e-16 | 1.74575e-5 | 7307892 | 4445614 |

Final sampled P/Q/A and terminal channels compared to preserved synchronized v11/v12 numerical references:

| Case | Base vs sync 4 mm | Base vs sync 2 mm | Budget vs sync 2 mm | Budget vs 2 mm gate (1%) |
|---|---:|---:|---:|---|
| Matthys | 0.125033% | 1.117019% | 0.704283% | PASS |
| ADAN | 0.828919% | 3.336485% | 1.676025% | FAIL |

The budget plans are now actually simulated. They improve agreement with the global fine reference but ADAN remains above 1%; neither is a certified mesh-independent solution. Space/time errors are mixed. The cache counts avoided nonlinear node evaluations, not end-to-end speedup. No controlled timing comparison was performed; long runs shared the machine. The frozen predictor remains first-order at the interface as previously documented. Author raw-data authentication and Mynard full circulation/3D FSI validation remain open.

## Reproduction and independent receipts

Build `boileau-loaded-network` with the pinned dependencies. Use the v13 commands and add `--reuse-junctions`. For the long cases use 24 cycles (Matthys) and 16 (ADAN), with the same original 4 mm mesh or `--mesh-plan validation/v13/<case>-budget.yaml`. Retain `--initial-pressure 10000 --initial-load-pressure 10000` for ADAN. Save first-cycle trajectories/log/exit as `<case>-cache.*`, and long cases in `long/<case>-base.*` and `long/<case>-budget.*`. The independent audit verifies the archived v13, v11 and v12 raw hashes, the exact base first-cycle prefix, actual local mesh counts, step and node counters, independent initial volume and time-phase matching, and preserves failures of the comparison gate:

```sh
python tests/audit_lts_v14.py EXTRACTED_V13_EVIDENCE_ROOT EXTRACTED_V12_EVIDENCE_ROOT/v12 V14_EVIDENCE_ROOT
```

Full audit SHA-256: `ba13b6aa06aef6900ef1b30f046d010adb812b46166fa0dd64b4a99bcf0604d2`. Raw/log hashes are recorded in that JSON in the evidence archive. The full v14 audit and raw trajectories remain in the separate validation deliverable.
