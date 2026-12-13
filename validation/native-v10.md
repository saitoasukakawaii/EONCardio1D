# COUPLE1D-18/22 — large supplied networks and strict junction conservation

## Implementation

`solver.couplingConservativeJunctions: true` opts into refinement of internal numerical-flux states when the legacy mixed-unit root leaves a mass residual greater than `1e-18 + 1e-12*sum(abs(Q))` m3/s. For outward flow Q and fixed outgoing characteristic, define the common head H = p/rho + u^2/2 - R*Q/rho. Its local derivative is `dH/dQ = -c/A - R/rho`. A common-head Newton correction solves the mass row analytically, then re-solves each characteristic, with scaled mass/head residual checks, line search, existing face CFL and independent junction audits. A rejected trial rolls back the complete network. The legacy standalone solver and default coupling paths are unchanged. Already mass-qualified legacy roots retain the previous independent head/characteristic audit.

The benchmark driver now accepts uniform or linear-taper elastic geometry, including explicit h0/hR or the existing thickness fit. It independently reconstructs the cell geometry, checks the actual initial fields and reports pressure from each central cell's own wall law. `--initial-pressure` and `--initial-load-pressure` are separate opt-in values; the latter defaults to reservoir pressure. `--balanced` selects the previously merged pressure-balanced reconstruction; `--strict-junction` enables refinement and the tighter 1e-14 m3 benchmark ledger gate. No input file was overwritten.

## Baseline results (not all passed)

Supplied `input/matthys2007/Matthys2007.yaml` has 37 vessel segments, 16 resistive terminals; supplied `input/adan56/adan56.yaml` has 77 segments, 31 RCR terminals. The latter filename does not prove equivalence to the paper's ADAN56 network. The official author archive DOI https://doi.org/10.6084/m9.figshare.1586944 was not accessible from this runtime (DNS/remote fetch failed). No authenticated paper waveform comparison is claimed. Baseline: MC, original area reconstruction and junction root, target spacing 8/4 mm, 12/10 cycles, zero velocity, initial vascular pressure 0/10000 Pa, ADAN initial capacitor pressure 10000 Pa. These initialization choices are explicit numerical experiments, not a claimed exact author protocol.

| Case | Grid | Sampled max mass drift (m3) | Last two cycles max relative Linf | Mass gate | Periodic gate |
|---|---|---:|---:|---|---|
| Matthys | 8 mm | 3.14743e-13 | 0.0173347 | PASS | FAIL |
| Matthys | 4 mm | 1.41251e-12 | 0.0173672 | FAIL | FAIL |
| ADAN supplied | 8 mm | 2.30246e-12 | 0.00114649 | FAIL | FAIL |
| ADAN supplied | 4 mm | 1.32649e-13 | 0.000484678 | PASS | PASS |

Both original grid agreement gates fail (max relative L2 0.331779 and 0.0904047; tolerance 0.01). Failed simulations reached the requested end time but exited nonzero on the mass gate. All four raw trajectories are retained. No formal spatial or temporal order is established.

## Strict refinement: first-cycle matched experiments

On 4 mm target spacing, compare identical input, initial pressure, load pressure and sampling, changing only the junction option. Independent initial inventory and sampled ledgers use the supplied YAML and raw CSV, not the solver-reported mass_error as the reference.

| Case | Legacy first-cycle sampled drift (m3) | Strict first-cycle sampled drift (m3) | Steps | Retries |
|---|---:|---:|---:|---:|
| Matthys | 5.8983571e-14 | 3.9810549e-19 | 6400 | 0 |
| ADAN supplied | 1.7635792e-14 | 2.2419268e-17 | 10596 | 0 |

Both pass the tighter 1e-14 m3 strict gate; the maximum terminal pressure residual is below 1e-5 Pa. The 4 mm experiments used the local v9 kernel plus strict refinement (the pressure-balanced option was off). After synchronizing the exact previously merged pressure-balanced taper core, local serial targeted CTest passed 3/3: the existing tapered Y and new 8 mm strict one-period smoke cases. Full remote CI and long-period strict refinement still require qualification. The first-cycle improvement does not close the periodic or grid gates.

## Reproduce strict first-cycle experiments

```
build/boileau-loaded-network input/matthys2007/Matthys2007.yaml .004 1 matthys-strict-004.csv --strict-junction
build/boileau-loaded-network input/adan56/adan56.yaml .004 1 adan-strict-004.csv --strict-junction --initial-pressure 10000 --initial-load-pressure 10000
```

For baseline runs omit `--strict-junction`, select .008 and .004 and 12 or 10 cycles, output `matthys-008.csv`, `matthys-004.csv`, `adan-008.csv`, `adan-004.csv`. Run `python tests/audit_large_network.py <directory>`; it retains failed legacy gates in JSON and rejects a failed strict smoke. See `native-v10-large-audit.json`. Prior v9 validated cases were not rerun as independent long validations. Remaining: pressure-balanced grid sensitivity, long strict qualification, official author data, Mynard physiological network, and actual native 3D/FSI backend.
