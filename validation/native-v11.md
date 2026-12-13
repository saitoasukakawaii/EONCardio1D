# COUPLE1D-18/20/22 — direct terminal impedance and long large-network qualification

## Direct single-step boundary solve

At fixed outgoing characteristic w = u_n + I(A), the explicit FV predictor fixes the interior state independently of the external command. The exact held-flow R/RCR step-mean pressure is affine: p_load = p0 + Z*Q, Z = dp_load/dQ >= 0. The local residual F(A) = p(A) - p0 - Z*A*(w-I(A)) has derivative with respect to log(A) equal to rho*c^2 + Z*A*(c-u_n), positive for an admissible subcritical face. `Control::impedance` solves this scalar problem in log-area with backtracking, then the existing FV step advances once. It rejects invalid impedance, unrepresentable physical roots, and use in a subcycled window. `advanceLoadedNetworkDirect()` independently evaluates the actual terminal pressure and volume after the trial; 1D and all loads are committed only on acceptance. The former outer Newton algorithm remains the default/reference. `--direct-terminal` is opt-in. No full-network analytic Jacobian, higher-order macro coupling or 3D/FSI claim is made.

The 160-step native arterial and elastic collapsible-venous Y tests each have an R and RCR outlet and force both flow directions. Direct/reference comparison uses the same fixed step, initial state and parameters, with independent volume accounting. Infeasible local pressure and a frozen RCR impedance in a macro window are rejected. Trial rollback is checked against the full committed checkpoint.

| Network | Full trials reference/direct | Max terminal pressure difference (Pa) | Max flow difference (m3/s) | Max relative cell area difference | Max direct inventory drift (m3) |
|---|---:|---:|---:|---:|---:|
| Arterial Y | 481/160 | 1.09649e-8 | 5.31521e-17 | 6.89789e-13 | 1.12200e-21 |
| Venous Y | 480/160 | 1.51106e-8 | 7.53226e-17 | 4.30597e-13 | 7.61737e-22 |

These are full-network trial counts, not local Newton iteration counts or a hardware speedup. The 24 analytic local cases also cover both orientations, forward/reverse/zero flow, and impedances 0 through 1e12 Pa s/m3.

## Long strict runs

Four new runs use the same original input files as v10, MC, the existing pressure-balanced arterial reconstruction, strict junction refinement and direct terminal solve. The zero-flow starting pressures, load pressures and sampling are unchanged from v10. Matthys now runs 24 periods, ADAN 16. The 77 supplied segments are not asserted to be an authenticated ADAN56 author dataset. Both independent inventory and final **two consecutive** phase-matched sampled waveform comparisons pass. These compare 200 samples per period on every vessel midpoint P/Q/A and every terminal Pc/Q, not every FV state.

| Case | Target grid | Cycles | Steps | Max independent sampled mass drift (m3) | Worst final adjacent-cycle normalized Linf |
|---|---:|---:|---:|---:|---:|
| Matthys | 8 mm | 24 | 157724 | 1.05444e-15 | 1.66867e-5 |
| Matthys | 4 mm | 24 | 157650 | 1.09721e-16 | 1.75382e-5 |
| ADAN | 8 mm | 16 | 170334 | 9.69544e-16 | 1.36638e-5 |
| ADAN | 4 mm | 16 | 170352 | 3.46572e-17 | 1.64307e-5 |

All four exited zero with no retries, one full-network trial per accepted step, and a worst terminal pressure residual of 1.20e-8 Pa. `native-v11-large-audit.json` records exact raw SHA-256s, final two comparisons, unsampled solver counters, independent sampled ledgers and failed grid gates. These are not reruns of unchanged earlier tests: all four use the new terminal path and existing optional balanced reconstruction, at longer run lengths.

| Case | 8/4 mm worst pressure relative L2 | Flow relative L2 | Area relative L2 | Overall grid gate (1%) |
|---|---:|---:|---:|---|
| Matthys | 0.24673% | 4.13632% | 0.44259% | FAIL (RightCarotid flow) |
| ADAN | 0.25196% | 9.09672% | 0.26271% | FAIL (left_gastric flow) |

The previous legacy worst grid errors were 33.1779% and 9.04047%, respectively. The Matthys improvement cannot be attributed to the terminal solver alone: spatial reconstruction and run length also changed. ADAN is not improved at the worst channel. Keep the 1% gate; a finer mesh and targeted short-branch analysis are needed. Neither paper waveform reproduction nor formal order is established. No authenticated supplemental author waveform data was added.

## Reproduce and audit

```
for g in 008 004; do
  build/boileau-loaded-network input/matthys2007/Matthys2007.yaml "0.$g" 24 "matthys-$g.csv" --balanced --strict-junction --direct-terminal > "matthys-$g.log" 2>&1
  echo $? > "matthys-$g.exit"
  build/boileau-loaded-network input/adan56/adan56.yaml "0.$g" 16 "adan-$g.csv" --balanced --strict-junction --direct-terminal --initial-pressure 10000 --initial-load-pressure 10000 > "adan-$g.log" 2>&1
  echo $? > "adan-$g.exit"
done
python tests/audit_large_network_v11.py .
```

Native local serial and OpenMP (2 threads) targeted CTests pass 3/3 each: impedance comparison plus two large-network direct first-cycle tests. Both serial/OMP first-cycle CSVs are byte-identical (Matthys SHA-256 f38cee87234439605fa89f4fea3a64643d1a8eac6de81061d4aef479025a13dc; ADAN 21d566f1b2b9ffe40da3ea4ad98fd00d10df359c80294faebbd0a3d66df0abbd). The long runs were serial. Build used the existing pinned native dependency installation, strict FP. Remote full CI remains required before merging v11. Previous v10 merged CI passed 30/30 each and both pinned external adapter tests.
