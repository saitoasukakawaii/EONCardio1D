#!/usr/bin/env python3
"""Independent long-run v11 audit; preserves failed spatial convergence gates."""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import yaml
from audit_large_network import CASES, audit, digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    result = {}
    for name, (rel, vessels, outlets, _, p, lp) in CASES.items():
        config = args.source / rel
        cfg = yaml.safe_load(config.read_text())
        inlet = next(v for v in cfg['network'] if v.get('inlet') == 'Q')
        inflow = config.parent / inlet['inlet file']
        period = float(np.loadtxt(inflow)[-1, 0])
        if len(cfg['network']) != vessels or sum('outletType' in v for v in cfg['network']) != outlets:
            raise ValueError('unexpected supplied topology')
        cycles = 24 if name == 'matthys' else 16
        data = []
        record = {'config_sha256': digest(config), 'inflow_sha256': digest(inflow),
                  'vessels': vessels, 'outlets': outlets, 'period_s': period}
        for grid in (8, 4):
            stem = args.directory / f'{name}-{grid:03d}'
            raw = stem.with_suffix('.csv')
            x, r = audit(raw, cfg, grid / 1000., period, cycles, p, lp, True)
            channels = [k for k in x.dtype.names if '_mid_' in k or k.startswith('load')]
            prior = {k: float(np.max(abs(x[k][-400:-200] - x[k][-600:-400])) /
                              max(np.max(abs(x[k][-400:-200])), 1e-30)) for k in channels}
            worst = max(prior, key=prior.get)
            r['previous_periodic_gate'] = {'channel': worst, 'max_relative_linf': prior[worst],
                                           'pass': prior[worst] < 1e-3}
            r['two_consecutive_periodic_passes'] = r['periodic_gate']['pass'] and r['previous_periodic_gate']['pass']
            # The independent CSV inventory audit is primary; the solver log supplies
            # actual step/retry counters and max (unsampled) terminal pressure residual.
            log = stem.with_suffix('.log').read_text()
            required = 'well_balanced=1 strict_junction=1 direct_terminal=1'
            if required not in log or stem.with_suffix('.exit').read_text().strip() != '0':
                raise ValueError('missing accepted direct/strict/balanced run')
            summary = re.findall(r'^cycles=(\d+) steps=(\d+) retries=(\d+) Newton_iterations=(\d+) accepted_step_network_trials=(\d+) max_mass_drift_m3=([\d.eE+-]+) max_pressure_residual_pa=([\d.eE+-]+)$', log, re.M)
            if len(summary) != 1:
                raise ValueError('missing unique run counters')
            cy, steps, retries, iterations, trials = map(int, summary[0][:5])
            mass, pressure = map(float, summary[0][5:])
            if cy != cycles or steps <= 0 or trials != steps or retries != 0 or iterations != 0 or mass > 1e-14 or pressure > 1e-5:
                raise ValueError('unexpected run counters/failed numerical gate')
            r.update(steps=steps, accepted_step_network_trials=trials, retries=retries,
                     max_solver_balance_m3=mass, max_terminal_pressure_residual_pa=pressure,
                     log_sha256=digest(stem.with_suffix('.log')))
            if not r['mass_pass'] or not r['two_consecutive_periodic_passes']:
                raise ValueError('long strict mass or periodic gate failed')
            record[f'grid_{grid}mm'] = r
            data.append(x)
        a, b = data
        grid = {k: float(np.linalg.norm(a[k][-200:] - b[k][-200:]) /
                         max(np.linalg.norm(b[k][-200:]), 1e-30)) for k in channels}
        worst = max(grid, key=grid.get)
        record['grid_gate'] = {'channel': worst, 'max_relative_l2': grid[worst], 'limit': .01,
                               'pass': grid[worst] < .01}
        for suffix in ('_mid_p', '_mid_q', '_mid_area'):
            selected = [k for k in channels if k.endswith(suffix)]
            k = max(selected, key=grid.get)
            record['grid_gate'][suffix[5:]] = {'channel': k, 'relative_l2': grid[k]}
        record['literature_reproduction'] = 'not established'
        result[name] = record
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
