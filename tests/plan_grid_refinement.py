#!/usr/bin/env python3
"""Plan deterministic, offline vessel refinement from phase-matched P/Q/A data.

The estimate is a difference indicator, not an a posteriori error bound.
Refine flagged vessels and their topological neighbors; never modify source YAML.
CSV labels are read literally (NumPy name sanitization can change vessel IDs).
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import yaml

FIELDS = ('p', 'q', 'area')
LEDGER = ('cycle', 'phase', 't', 'volume_1d', 'storage_load', 'net_in', 'net_distal', 'mass_error')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_case(config):
    cfg = yaml.safe_load(Path(config).read_text())
    vessels = cfg['network']
    labels = [v['label'] for v in vessels]
    if not labels or len(set(labels)) != len(labels):
        raise ValueError('empty or duplicate vessel labels')
    if any(not isinstance(label, str) or not label for label in labels):
        raise ValueError('invalid vessel label')
    inlet = [v for v in vessels if v.get('inlet') == 'Q']
    if len(inlet) != 1:
        raise ValueError('expected one prescribed inlet')
    period = float(np.loadtxt(Path(config).parent / inlet[0]['inlet file'])[-1, 0])
    if not math.isfinite(period) or period <= 0:
        raise ValueError('invalid period')
    return cfg, vessels, labels, period


def read_waveforms(path, labels, period, periodic_tol=1e-3):
    with Path(path).open(newline='') as f:
        header = next(csv.reader(f))
        if len(set(header)) != len(header) or tuple(header[:8]) != LEDGER:
            raise ValueError('duplicate columns or invalid ledger header')
        x = np.loadtxt(f, delimiter=',', ndmin=2)
    if x.shape[1] != len(header) or x.shape[0] < 600 or x.shape[0] % 200 or not np.isfinite(x).all():
        raise ValueError('incomplete/nonfinite waveform matrix (need at least three full periods)')
    col = {k: i for i, k in enumerate(header)}
    names = [label + '_mid_' + field for label in labels for field in FIELDS]
    if any(k not in col for k in names):
        raise ValueError('missing literal vessel waveform label')
    cycles = len(x) // 200
    beat = np.repeat(np.arange(1, cycles + 1), 200)
    phase = np.tile(np.arange(1, 201) / 200., cycles)
    if not np.array_equal(x[:, col['cycle']], beat) or not np.allclose(x[:, col['phase']], phase, rtol=0, atol=1e-15) or not np.allclose(x[:, col['t']], (beat - 1 + phase) * period, rtol=0, atol=1e-12):
        raise ValueError('incompatible phase/time sampling')
    if np.any(x[:, col['volume_1d']] <= 0) or any(np.any(x[:, col[k]] <= 0) for k in names if k.endswith('_mid_area')):
        raise ValueError('nonpositive inventory or area')
    # Require the last two sampled cycles to pass consecutively before ranking.
    channels = [k for k in header if k in names or k.startswith('load')]
    checks = []
    for offset in (400, 200):
        hi = len(x) - offset + 200
        b, a = x[hi-200:hi], x[hi-400:hi-200]
        errs = {k: float(np.max(abs(b[:, col[k]] - a[:, col[k]])) / max(np.max(abs(b[:, col[k]])), 1e-30)) for k in channels}
        worst = max(errs, key=errs.get)
        checks.append({'channel': worst, 'error': errs[worst]})
    if any(c['error'] >= periodic_tol for c in checks):
        raise ValueError('periodic convergence gate failed: ' + str(checks))
    return {k: x[-200:, col[k]] for k in channels}, {'cycles': cycles, 'periodic': checks, 'sha256': sha(path)}


def mesh_counts(vessels, dx):
    if not math.isfinite(dx) or dx <= 0:
        raise ValueError('invalid mesh spacing')
    counts = {}
    for v in vessels:
        length = float(v['L'])
        if not math.isfinite(length) or length <= 0:
            raise ValueError('invalid vessel length')
        n = max(4, math.ceil(length / dx))
        if n > 100000:
            raise ValueError('excessive cell count')
        counts[v['label']] = n
    return counts


def compare(coarse, fine, labels):
    result = {}
    for label in labels:
        result[label] = {}
        for f in FIELDS:
            key = label + '_mid_' + f
            a, b = coarse[key], fine[key]
            d = a - b
            result[label][f] = {'relative_l2': float(np.linalg.norm(d) / max(np.linalg.norm(b), 1e-30)),
                                'absolute_rms': float(np.sqrt(np.mean(d*d))), 'reference_peak_abs': float(np.max(abs(b)))}
    return result


def select(vessels, errors, counts, threshold, factor, hops):
    if not math.isfinite(threshold) or threshold <= 0 or factor < 2 or hops < 0:
        raise ValueError('invalid plan policy')
    seeds = {label for label, e in errors.items() if max(v['relative_l2'] for v in e.values()) >= threshold}
    selected = set(seeds)
    # Expand through node incidence: a short upstream segment can dominate a
    # downstream channel's error. No claims of guaranteed error reduction.
    for _ in range(hops):
        nodes = {v[k] for v in vessels if v['label'] in selected for k in ('sn', 'tn')}
        selected.update(v['label'] for v in vessels if v['sn'] in nodes or v['tn'] in nodes)
    plan = {label: counts[label] * factor for label in counts if label in selected}
    if any(n > 100000 for n in plan.values()):
        raise ValueError('refined cell count exceeds native driver limit')
    return seeds, plan


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('config', type=Path)
    p.add_argument('coarse', type=Path)
    p.add_argument('fine', type=Path)
    p.add_argument('plan', type=Path)
    p.add_argument('--fine-dx', type=float, required=True)
    p.add_argument('--coarse-dx', type=float, required=True)
    p.add_argument('--threshold', type=float, default=.01)
    p.add_argument('--factor', type=int, default=2)
    p.add_argument('--hops', type=int, default=1)
    args = p.parse_args()
    if not args.coarse_dx > args.fine_dx:
        raise ValueError('coarse spacing must exceed fine spacing')
    _, vessels, labels, period = load_case(args.config)
    a, ar = read_waveforms(args.coarse, labels, period)
    b, br = read_waveforms(args.fine, labels, period)
    errors = compare(a, b, labels)
    coarse = mesh_counts(vessels, args.coarse_dx)
    fine = mesh_counts(vessels, args.fine_dx)
    seeds, plan = select(vessels, errors, fine, args.threshold, args.factor, args.hops)
    # Empty plan means no changes are recommended; omit the option at runtime.
    args.plan.write_text(yaml.safe_dump(plan, sort_keys=False))
    report = {'config_sha256': sha(args.config), 'coarse': ar, 'fine': br,
              'policy': {'threshold': args.threshold, 'factor': args.factor, 'hops': args.hops},
              'coarse_cells': sum(coarse.values()), 'fine_cells': sum(fine.values()),
              'unchanged_vessels': [k for k in labels if coarse[k] == fine[k]],
              'seed_labels': sorted(seeds), 'refined_labels': list(plan),
              'planned_cells': sum(plan.get(k, n) for k, n in fine.items()),
              'errors': errors, 'plan_sha256': sha(args.plan),
              'interpretation': 'sampled difference indicator; not a certified spatial error estimate'}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
