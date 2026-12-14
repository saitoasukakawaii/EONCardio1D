#!/usr/bin/env python3
"""CFL-aware offline mesh suggestions, not a certified error or cost bound.

The supplied CFL profile must correspond to the same baseline cell counts.
Scaling local dt by old/new cell count freezes wave-speed estimates; actual
new-grid CFL and waveform error must be independently measured after a run.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import yaml

from plan_grid_refinement import compare, load_case, mesh_counts, read_waveforms, sha


def read_profile(path, counts):
    result = {}
    with Path(path).open(newline='') as stream:
        rows = csv.DictReader(stream)
        if rows.fieldnames != ['label', 'cells', 'initial_limit_s', 'sampled_min_limit_s']:
            raise ValueError('invalid CFL profile columns')
        for row in rows:
            label = row['label']
            if label not in counts or label in result or int(row['cells']) != counts[label]:
                raise ValueError('CFL profile label/count mismatch: ' + label)
            a, b = float(row['initial_limit_s']), float(row['sampled_min_limit_s'])
            if not (math.isfinite(a) and math.isfinite(b) and 0 < b <= a):
                raise ValueError('invalid CFL profile value: ' + label)
            result[label] = b
    if set(result) != set(counts):
        raise ValueError('incomplete CFL profile')
    return result


def estimate(counts, base, limits, factor=2., fraction=.5):
    if not (set(counts) == set(base) == set(limits)) or not counts:
        raise ValueError('incompatible work estimate inputs')
    if not (math.isfinite(factor) and 1 <= factor <= 64 and math.isfinite(fraction) and 0 < fraction <= 1):
        raise ValueError('invalid LTS scheduling policy')
    if any(type(n) is not int or n <= 0 or type(base[k]) is not int or base[k] <= 0 or
           not math.isfinite(limits[k]) or limits[k] <= 0 for k, n in counts.items()):
        raise ValueError('invalid estimate count or limit')
    dt = {k: limits[k] * base[k] / n for k, n in counts.items()}
    bottleneck = min(dt, key=dt.get)
    macro = factor * dt[bottleneck]
    updates = {}
    for k, value in dt.items():
        n = 1
        while macro / n > fraction * value:
            n *= 2
        updates[k] = n
    # Cell updates per second, not measured wall-clock or node-solve work.
    return {'cells': sum(counts.values()), 'predicted_min_cfl_s': dt[bottleneck], 'bottleneck': bottleneck,
            'synchronous_cell_updates_per_s': sum(counts.values()) / (fraction * dt[bottleneck]),
            'dyadic_cell_updates_per_s': sum(counts[k] * updates[k] for k in counts) / macro,
            'dyadic_ticks': max(updates.values())}


def choose(vessels, scores, base, target, limits, threshold=.01, hops=1,
           budget=1., min_cfl_ratio=.5, factor=2., fraction=.5):
    labels = [v['label'] for v in vessels]
    if len(set(labels)) != len(labels) or not (set(labels) == set(scores) == set(base) == set(target) == set(limits)):
        raise ValueError('inconsistent vessel maps')
    if any(not math.isfinite(v) or v < 0 for v in scores.values()) or any(target[k] < base[k] for k in base):
        raise ValueError('invalid scores or target grid')
    if not (math.isfinite(threshold) and threshold > 0 and type(hops) is int and hops >= 0 and
            math.isfinite(budget) and budget > 0 and math.isfinite(min_cfl_ratio) and 0 < min_cfl_ratio <= 1):
        raise ValueError('invalid refinement policy')
    base_cost = estimate(base, base, limits, factor, fraction)
    target_cost = estimate(target, base, limits, factor, fraction)
    max_work = budget * target_cost['synchronous_cell_updates_per_s']
    min_dt = min_cfl_ratio * base_cost['predicted_min_cfl_s']
    if base_cost['synchronous_cell_updates_per_s'] > max_work or base_cost['predicted_min_cfl_s'] < min_dt:
        raise ValueError('budget excludes even the baseline grid')
    chosen = dict(base)
    accepted, deferred = [], []
    seeds = sorted((k for k in labels if scores[k] >= threshold), key=lambda k: (-scores[k], k))
    for seed in seeds:
        group = {seed}
        for _ in range(hops):
            nodes = {v[k] for v in vessels if v['label'] in group for k in ('sn', 'tn')}
            group.update(v['label'] for v in vessels if v['sn'] in nodes or v['tn'] in nodes)
        candidate = {k: target[k] if k in group else chosen[k] for k in labels}
        receipt = estimate(candidate, base, limits, factor, fraction)
        if receipt['predicted_min_cfl_s'] < min_dt or receipt['synchronous_cell_updates_per_s'] > max_work:
            deferred.append({'seed': seed, 'score': scores[seed], 'reason': 'CFL or synchronous work budget'})
            continue
        chosen = candidate
        accepted.append(seed)
    plan = {k: chosen[k] for k in labels if chosen[k] > base[k]}
    return plan, {'accepted_seeds': accepted, 'deferred_seeds': deferred, 'baseline': base_cost,
                  'global_target': target_cost, 'planned': estimate(chosen, base, limits, factor, fraction),
                  'max_sync_work': max_work, 'min_predicted_cfl_s': min_dt}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('config', 'coarse', 'fine', 'profile', 'plan'):
        p.add_argument(name, type=Path)
    p.add_argument('--base-dx', type=float, default=.004)
    p.add_argument('--target-dx', type=float, default=.002)
    p.add_argument('--threshold', type=float, default=.01)
    p.add_argument('--hops', type=int, default=1)
    p.add_argument('--budget', type=float, default=1.)
    p.add_argument('--min-cfl-ratio', type=float, default=.5)
    args = p.parse_args()
    if not args.base_dx > args.target_dx:
        raise ValueError('target spacing must be finer')
    _, vessels, labels, period = load_case(args.config)
    coarse, cm = read_waveforms(args.coarse, labels, period)
    fine, fm = read_waveforms(args.fine, labels, period)
    base, target = mesh_counts(vessels, args.base_dx), mesh_counts(vessels, args.target_dx)
    limits = read_profile(args.profile, base)
    scores = {k: max(v['relative_l2'] for v in e.values()) for k, e in compare(coarse, fine, labels).items()}
    plan, report = choose(vessels, scores, base, target, limits, args.threshold, args.hops, args.budget, args.min_cfl_ratio)
    args.plan.write_text(yaml.safe_dump(plan, sort_keys=False))
    report.update(profile_sha256=sha(args.profile), config_sha256=sha(args.config), plan_sha256=sha(args.plan),
                  baseline_waveforms=cm, target_waveforms=fm, scores=scores,
                  policy={'threshold': args.threshold, 'hops': args.hops, 'budget': args.budget,
                          'min_cfl_ratio': args.min_cfl_ratio, 'base_dx': args.base_dx, 'target_dx': args.target_dx},
                  interpretation='Sampled wave-speed proxy and offline mesh suggestion; no measured speedup or certified grid error.')
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
