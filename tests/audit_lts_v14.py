#!/usr/bin/env python3
"""Verify exact v13 cache replay, and new long LTS/mesh receipts.

Archived references are numerical trajectories, not author measurements.
All accepted and failed 1% grid comparisons remain explicit in the output.
"""
import argparse
import json
import re
import shlex
from pathlib import Path

import yaml

from audit_large_network import CASES, audit, digest
from audit_grid_refinement_v12 import comparison
from plan_grid_refinement import load_case, mesh_counts, read_waveforms


def receipt(stem, cells, nodes, cycles):
    log = stem.with_suffix('.log')
    text = log.read_text()
    if stem.with_suffix('.exit').read_text().strip() != '0':
        raise ValueError('native run did not finish successfully')
    step = re.findall(r'^cycles=(\d+) steps=(\d+) retries=(\d+) Newton_iterations=0 accepted_step_network_trials=(\d+) max_mass_drift_m3=([\d.eE+-]+) max_pressure_residual_pa=([\d.eE+-]+)$', text, re.M)
    lts = re.findall(r'^local_time_factor=2 microticks=(\d+) cell_updates=(\d+) all_fast_updates=(\d+) max_local_mass_m3=([\d.eE+-]+)$', text, re.M)
    reuse = re.findall(r'^junction_solves=(\d+) junction_reuses=(\d+)$', text, re.M)
    if any(len(x) != 1 for x in (step, lts, reuse)):
        raise ValueError('missing or duplicate run receipt')
    ncycle, steps, retries, trials = map(int, step[0][:4])
    mass, pressure = map(float, step[0][4:])
    ticks, work, fast = map(int, lts[0][:3]); local = float(lts[0][3])
    solves, hits = map(int, reuse[0])
    if ncycle != cycles or steps != trials or steps <= 0 or retries or fast != ticks*cells or not 0 < work <= fast or solves+hits != nodes*ticks or not steps*nodes <= solves or not 0 <= mass <= 1e-14 or not 0 <= local <= 1e-16 or not 0 <= pressure <= 1e-5:
        raise ValueError('invalid native work or conservation receipt')
    return dict(steps=steps, retries=retries, ticks=ticks, cell_updates=work,
                all_fast_updates=fast, junction_solves=solves, junction_reuses=hits,
                reuse_fraction=hits/(solves+hits), max_solver_mass_m3=mass,
                max_local_mass_m3=local, max_pressure_residual_pa=pressure,
                log_sha256=digest(log))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('previous', type=Path, help='extracted v13 evidence root (v13/, v11/)')
    p.add_argument('fine', type=Path, help='extracted v12 evidence v12/ directory')
    p.add_argument('current', type=Path, help='v14 evidence root (cache files and long/)')
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args = p.parse_args(); root = args.source
    v11 = json.loads((root/'validation/native-v11-large-audit.json').read_text())
    v12 = json.loads((root/'validation/native-v12-grid-summary.json').read_text())
    v13 = json.loads((root/'validation/native-v13-lts-audit.json').read_text())
    report = {}
    for name, (rel, nv, nl, _, p0, lp) in CASES.items():
        cfg, vessels, labels, period = load_case(root/rel)
        inlet = next(v for v in vessels if v.get('inlet') == 'Q')
        if digest(root/rel) != v11[name]['config_sha256'] or digest((root/rel).parent/inlet['inlet file']) != v11[name]['inflow_sha256'] or len(vessels) != nv:
            raise ValueError('case provenance changed')
        nodes = len({v['sn'] for v in vessels} & {v['tn'] for v in vessels})
        first = args.current/f'{name}-cache.csv'
        if digest(first) != v13[name]['raw_sha256'] or digest(args.previous/'v13'/f'{name}-lts.csv') != digest(first):
            raise ValueError('cache trajectory not byte-identical to archived v13')
        first_rec = receipt(first, v13[name]['cells'], nodes, 1)
        if first_rec['junction_reuses'] == 0 or first_rec['ticks'] != v13[name]['microticks'] or first_rec['cell_updates'] != v13[name]['cell_updates']:
            raise ValueError('cache replay work mismatch')
        first_rec['raw_sha256'] = digest(first)
        cycles = v11[name]['grid_4mm']['cycles']
        old = args.previous/'v11'/f'{name}-004.csv'
        fine = args.fine/f'{name}-002.csv'
        fine_hash = next(row[8] for row in v12['runs'] if row[0] == name and row[1] == '002')
        if digest(old) != v11[name]['grid_4mm']['sha256'] or digest(fine) != fine_hash:
            raise ValueError('archived reference checksum changed')
        waves = {}; runs = {}
        waves['sync4'], _ = read_waveforms(old, labels, period)
        waves['sync2'], _ = read_waveforms(fine, labels, period)
        for mesh in ('base', 'budget'):
            raw = args.current/'long'/f'{name}-{mesh}.csv'
            plan = yaml.safe_load((root/f'validation/v13/{name}-budget.yaml').read_text()) if mesh == 'budget' else {}
            _, ledger = audit(raw, cfg, .004, period, cycles, p0, lp, True, mesh_plan=plan)
            waves[mesh], meta = read_waveforms(raw, labels, period, periodic_tol=float('inf'))
            expected = mesh_counts(vessels, .004); expected.update(plan)
            rec = receipt(raw, sum(expected.values()), nodes, cycles)
            text = raw.with_suffix('.log').read_text()
            if mesh == 'budget':
                mesh_rows = [shlex.split(line) for line in text.splitlines() if line.startswith('mesh_cells ')]
                if mesh_rows != [['mesh_cells', k, str(expected[k])] for k in labels]:
                    raise ValueError('budget mesh receipt mismatch')
            elif not raw.read_bytes().startswith(first.read_bytes()):
                raise ValueError('long base run differs from exact first-cycle replay')
            if not ledger['mass_pass'] or ledger['cells'] != sum(expected.values()):
                raise ValueError('long inventory gate failed')
            rec.update(ledger, periodic_two_comparisons=meta['periodic'],
                       periodic_pass=all(c['error'] < .001 for c in meta['periodic']))
            runs[mesh] = rec
        report[name] = dict(cache_first=first_rec, long_runs=runs,
                            comparisons={f'{a}_vs_{b}': comparison(waves[a], waves[b], labels)
                                         for a,b in [('base','sync4'), ('budget','sync2'), ('base','sync2'), ('budget','base')]},
                            interpretation='cache exact first cycle; changed time integration and meshes in long runs; no formal temporal order or author-data claim')
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
