#!/usr/bin/env python3
"""Independent four-mesh audit using v11 receipts and new v12 raw trajectories."""
import argparse
import json
import re
import shlex
from pathlib import Path

import numpy as np
import yaml

from audit_large_network import CASES, audit, digest
from plan_grid_refinement import load_case, read_waveforms, compare, mesh_counts, select


def audit_run(stem, cfg, vessels, labels, period, cycles, dx, p, lp, plan=None):
    raw, log = stem.with_suffix('.csv'), stem.with_suffix('.log')
    overrides = {} if plan is None else plan
    _, receipt = audit(raw, cfg, dx, period, cycles, p, lp, True, mesh_plan=overrides)
    wave, meta = read_waveforms(raw, labels, period)
    expected = mesh_counts(vessels, dx)
    expected.update(overrides)
    text = log.read_text()
    topology = re.findall(r'^vessels=(\d+) cells=(\d+) outlets=(\d+) well_balanced=1 strict_junction=1 direct_terminal=1$', text, re.M)
    if len(topology) != 1 or tuple(map(int, topology[0])) != (len(vessels), sum(expected.values()), sum('outletType' in v for v in vessels)):
        raise ValueError('native mesh or topology receipt mismatch')
    if plan is not None:
        actual = [shlex.split(s) for s in text.splitlines() if s.startswith('mesh_cells ')]
        if actual != [['mesh_cells', label, str(expected[label])] for label in labels]:
            raise ValueError('local per-vessel mesh receipt mismatch')
    summary = re.findall(r'^cycles=(\d+) steps=(\d+) retries=(\d+) Newton_iterations=(\d+) accepted_step_network_trials=(\d+) max_mass_drift_m3=([\d.eE+-]+) max_pressure_residual_pa=([\d.eE+-]+)$', text, re.M)
    if len(summary) != 1 or stem.with_suffix('.exit').read_text().strip() != '0':
        raise ValueError('run not accepted')
    cy, steps, retries, iterations, trials = map(int, summary[0][:5])
    mass, pressure = map(float, summary[0][5:])
    if cy != cycles or steps <= 0 or trials != steps or retries != 0 or iterations != 0 or not (0 <= mass <= 1e-14) or not (0 <= pressure <= 1e-5) or not receipt['mass_pass']:
        raise ValueError('mass/pressure/step-count gate failed')
    receipt.update(steps=steps, retries=retries, trials=trials, max_solver_mass_m3=mass,
                   max_terminal_pressure_residual_pa=pressure, periodic_two_comparisons=meta['periodic'],
                   log_sha256=digest(log))
    return wave, receipt


def comparison(a, b, labels):
    errors = compare(a, b, labels)
    out = {}
    for field in ('p', 'q', 'area'):
        ranked = sorted(labels, key=lambda label: errors[label][field]['relative_l2'], reverse=True)
        out[field] = {'worst': [{'label': label, **errors[label][field]} for label in ranked[:5]]}
    terminal = [k for k in b if k.startswith('load')]
    if not terminal or set(a) != set(b):
        raise ValueError('incompatible terminal or waveform channels')
    error = {k: float(np.linalg.norm(a[k]-b[k]) / max(np.linalg.norm(b[k]), 1e-30)) for k in terminal}
    key = max(error, key=error.get)
    out['terminal'] = {'channel': key, 'relative_l2': error[key]}
    out['max_relative_l2'] = max(error[key], *(out[k]['worst'][0]['relative_l2'] for k in ('p', 'q', 'area')))
    out['gate_1_percent'] = out['max_relative_l2'] < .01
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('previous', type=Path)
    p.add_argument('current', type=Path)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args = p.parse_args()
    result = {}
    for case, (rel, _, _, _, p0, lp) in CASES.items():
        cfg, vessels, labels, period = load_case(args.source / rel)
        cycles = 24 if case == 'matthys' else 16
        wave, receipts = {}, {}
        for name, folder, dx in [('008', args.previous, .008), ('004', args.previous, .004), ('002', args.current, .002)]:
            wave[name], receipts[name] = audit_run(folder / f'{case}-{name}', cfg, vessels, labels, period, cycles, dx, p0, lp)
        plan_file = args.current / f'{case}-plan.yaml'
        plan = yaml.safe_load(plan_file.read_text())
        seeds, expected = select(vessels, compare(wave['008'], wave['004'], labels), mesh_counts(vessels, .004), .01, 2, 1)
        if plan != expected:
            raise ValueError('local mesh plan not reproducible from v11 data')
        wave['local'], receipts['local'] = audit_run(args.current / f'{case}-local', cfg, vessels, labels, period, cycles, .004, p0, lp, plan)
        result[case] = {'runs': receipts, 'plan_sha256': digest(plan_file), 'seed_count': len(seeds), 'refined_count': len(plan),
                        'local_vs_global_cells': receipts['local']['cells'] / receipts['002']['cells'],
                        'grid_comparisons': {f'{a}_vs_{b}': comparison(wave[a], wave[b], labels)
                                             for a, b in [('008', '004'), ('004', '002'), ('local', '002'), ('local', '004')]},
                        'interpretation': 'coupled space/time grid differences; 2 mm not an exact reference, no formal order or literature closure'}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
