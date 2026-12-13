# COUPLE1D-20/22: topology-aware offline mesh refinement

The v11 main baseline is `91f54f128a2104e15a257c56fc3b969a9652eaa7` (PR #7, both native configurations 33/33, both interop adapters passed). v12 changes the benchmark runner and independent verification tools; the 1D finite-volume and terminal-load kernels are unchanged.

`--mesh-plan FILE` accepts a YAML map of literal vessel labels to integer cell counts, no coarsening, no unknown or duplicate labels. The driver emits exact cell counts for independent inventory verification. `tests/plan_grid_refinement.py` requires two consecutive converged waveform comparisons; flags vessels with P/Q/A sampled relative L2 difference >= 1% on v11 8/4 mm grids, includes one-hop incident vessels and doubles their 4 mm cell counts. This is an offline indicator, not an a posteriori error bound or runtime AMR. The exact two plans are in `validation/v12/`. Minimum four-cell segments can become eight-cell segments, imposing a smaller global CFL step.

Four new runs use the same input files, strict/balanced/direct algorithms, initial pressures and run lengths as v11. No previous raw trajectories are recomputed. Both serial/OpenMP native mesh-plan CTests pass, including invalid entries; Python planner tests pass 2/2. The new four runs all pass the independent inventory gate 1e-14 m3 and consecutive sampled periodicity gate 1e-3; all have zero retries.

| Case | Mesh | Cells | Accepted steps | Max independent sampled inventory error (m3) | Final sampled periodic error |
|---|---|---:|---:|---:|---:|
| Matthys | 2 mm | 2628 | 272838 | 2.13046e-17 | 1.78958e-5 |
| Matthys | local | 2293 | 311238 | 1.45825e-17 | 1.78980e-5 |
| ADAN | 2 mm | 4494 | 170339 | 1.13431e-15 | 1.82813e-5 |
| ADAN | local | 3642 | 335272 | 2.38633e-16 | 1.77947e-5 |

The following comparisons use the same final-cycle phase samples in all channels. 2 mm is a numerical reference, not the exact solution. The differences include temporal discretization because CFL steps change.

| Case | 8/4 mm worst Q relative L2 | 4/2 mm | Local/2 mm | Local/2 mm all-channel 1% gate | Local/global cell-step ratio |
|---|---:|---:|---:|---|---:|
| Matthys | 4.13632% | 1.23946% | 0.127995% | PASS | 0.995329 |
| ADAN | 9.09672% | 4.11731% | 1.11857% | FAIL | 1.595108 |

Local refinement reduces cell count but is not necessarily cheaper; these cell-step products are workload proxies, not runtime measurements. For ADAN short-branch refinement nearly doubles the global step count, so this policy should not be promoted as an optimized default. The 4/2 mm difference gate still fails in both cases, the local-vs-2 mm agreement is not a proof of mesh independence, and author waveform authentication and formal convergence order remain open. In ADAN, the supplied topology has 77 segments, not an authenticated author ADAN56 dataset.

## Reproduce

Run the `boileau-loaded-network` target as in v11, with `0.002` in place of grid spacing for both global fine runs, or `0.004` and `--mesh-plan validation/v12/<case>-plan.yaml` for local runs. Use 24 cycles for Matthys, 16 for ADAN (initial pressures 10000 Pa in vessel and load); retain `--balanced --strict-junction --direct-terminal`. Save CSV, log and exit status as `<case>-002` or `<case>-local`. Use the unchanged v11 raw 8/4 mm records in a separate directory. Then run `python tests/audit_grid_refinement_v12.py V11_DIR V12_DIR`. The summary JSON records SHA-256 for all raw/log/plan files and the full independent JSON audit. The full raw records are kept in the evidence archive.
