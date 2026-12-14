#!/usr/bin/env python3
"""Incremental offline correction of an already simulated LTS mesh.

Use phase-matched current/reference trajectories and a CFL profile measured
on the CURRENT mesh. The frozen-speed work proxy is not a runtime or error
guarantee. Never coarsen, rerun, or modify the input case.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import yaml

from plan_cfl_budget import estimate, read_profile
from plan_grid_refinement import compare, load_case, mesh_counts, read_waveforms, sha


def read_current_counts(path, baseline):
    counts = dict(baseline)
    if path is None:
        return counts
    raw = Path(path).read_text()
    node = yaml.compose(raw, Loader=yaml.SafeLoader)
    if not isinstance(node, yaml.MappingNode):
        raise ValueError('current plan must be a mapping')
    seen = set()
    for key, value in node.value:
        if not isinstance(key, yaml.ScalarNode) or key.tag != 'tag:yaml.org,2002:str':
            raise ValueError('current plan keys must be literal vessel labels')
        if key.value in seen:
            raise ValueError('duplicate current plan label: ' + key.value)
        seen.add(key.value)
    overrides = yaml.safe_load(raw)
    for label, n in overrides.items():
        if label not in counts or type(n) is not int or not counts[label] <= n <= 100000:
            raise ValueError('invalid current mesh override: ' + str(label))
        counts[label] = n
    return counts


def choose_correction(vessels, scores, current, target, limits, threshold=.01,
                      hops=0, work_ratio=1.5, min_cfl_ratio=.5,
                      factor=2., fraction=.5):
    labels = sorted(current)
    if not labels or not (set(labels) == set(scores) == set(target) == set(limits)):
        raise ValueError('incompatible correction maps')
    if len(vessels) != len(labels) or {v['label'] for v in vessels} != set(labels):
        raise ValueError('invalid vessel topology')
    if any(type(current[k]) is not int or type(target[k]) is not int or
           not 4 <= current[k] <= target[k] <= 100000 or
           not math.isfinite(scores[k]) or scores[k] < 0 or
           not math.isfinite(limits[k]) or limits[k] <= 0 for k in labels):
        raise ValueError('invalid correction data')
    if not (math.isfinite(threshold) and threshold > 0 and
            type(hops) is int and 0 <= hops <= len(labels) and
            math.isfinite(work_ratio) and work_ratio >= 1 and
            math.isfinite(min_cfl_ratio) and 0 < min_cfl_ratio <= 1 and
            math.isfinite(factor) and 1 <= factor <= 64 and
            math.isfinite(fraction) and 0 < fraction <= 1):
        raise ValueError('invalid correction policy')

    # Preserve deterministic tie breaking in the existing work estimator.
    initial = {k: current[k] for k in labels}
    # Reject underflow/overflow before the dyadic scheduling loop.
    smallest = min(limits[k] * (current[k] / target[k]) for k in labels)
    largest = max(limits.values())
    if smallest <= 0 or smallest * fraction <= 0 or not math.isfinite(largest * factor):
        raise ValueError('unrepresentable CFL work estimate')
    def work(counts):
        receipt = estimate(counts, initial, limits, factor, fraction)
        if not all(math.isfinite(receipt[key]) and receipt[key] > 0 for key in
                   ('predicted_min_cfl_s', 'synchronous_cell_updates_per_s',
                    'dyadic_cell_updates_per_s')):
            raise ValueError('unrepresentable work receipt')
        return receipt

    baseline = work(initial)
    cap = work_ratio * baseline['dyadic_cell_updates_per_s']
    floor = min_cfl_ratio * baseline['predicted_min_cfl_s']
    if not math.isfinite(cap) or floor <= 0:
        raise ValueError('unrepresentable correction budget')
    chosen = dict(initial)
    actions = []
    for seed in sorted((k for k in labels if scores[k] >= threshold),
                       key=lambda k: (-scores[k], k)):
        group = {seed}
        for _ in range(hops):
            nodes = {v[end] for v in vessels if v['label'] in group for end in ('sn', 'tn')}
            group.update(v['label'] for v in vessels if v['sn'] in nodes or v['tn'] in nodes)
        remaining = {k: target[k] - chosen[k] for k in sorted(group) if target[k] > chosen[k]}
        if not remaining:
            actions.append({'seed': seed, 'status': 'at_target', 'score': scores[seed]})
            continue
        # Try the full target, then progressively smaller integer additions.
        # Dyadic work is discontinuous; do not use a monotone binary search.
        divisor = 1
        while True:
            additions = {k: (n + divisor - 1) // divisor for k, n in remaining.items()}
            candidate = {k: chosen[k] + additions.get(k, 0) for k in labels}
            receipt = work(candidate)
            if (receipt['predicted_min_cfl_s'] >= floor and
                    receipt['dyadic_cell_updates_per_s'] <= cap):
                chosen = candidate
                actions.append({'seed': seed, 'status': 'full' if divisor == 1 else 'partial',
                                'score': scores[seed], 'added_cells': additions})
                break
            if max(additions.values()) == 1:
                actions.append({'seed': seed, 'status': 'deferred', 'score': scores[seed],
                                'reason': 'dyadic work or CFL budget'})
                break
            divisor *= 2

    return chosen, {'actions': actions, 'current': baseline, 'planned': work(chosen),
                    'target': work({k: target[k] for k in labels}),
                    'max_predicted_dyadic_work': cap, 'min_predicted_cfl_s': floor,
                    'current_counts': initial, 'planned_counts': chosen}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('config', 'current', 'reference', 'profile', 'plan'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--current-plan', type=Path)
    parser.add_argument('--base-dx', type=float, default=.004)
    parser.add_argument('--target-dx', type=float, default=.002)
    parser.add_argument('--threshold', type=float, default=.01)
    parser.add_argument('--hops', type=int, default=0)
    parser.add_argument('--work-ratio', type=float, default=1.5)
    parser.add_argument('--min-cfl-ratio', type=float, default=.5)
    parser.add_argument('--factor', type=float, default=2.)
    parser.add_argument('--fraction', type=float, default=.5)
    args = parser.parse_args()
    if not args.base_dx > args.target_dx:
        raise ValueError('target spacing must be finer than base spacing')
    _, vessels, labels, period = load_case(args.config)
    original = mesh_counts(vessels, args.base_dx)
    current = read_current_counts(args.current_plan, original)
    target = {k: max(current[k], n) for k, n in mesh_counts(vessels, args.target_dx).items()}
    limits = read_profile(args.profile, current)
    a, ar = read_waveforms(args.current, labels, period)
    b, br = read_waveforms(args.reference, labels, period)
    if set(a) != set(b):
        raise ValueError('current/reference waveform channels differ')
    errors = compare(a, b, labels)
    scores = {k: max(v['relative_l2'] for v in fields.values()) for k, fields in errors.items()}
    # Terminal channels are monitored separately: their residuals cannot be
    # attributed to one vessel solely from these sampled trajectories.
    terminals = {k: float(np.linalg.norm(a[k] - b[k]) / max(np.linalg.norm(b[k]), 1e-30))
                 for k in a if k.startswith('load')}
    chosen, report = choose_correction(vessels, scores, current, target, limits,
                                       args.threshold, args.hops, args.work_ratio,
                                       args.min_cfl_ratio, args.factor, args.fraction)
    plan = {k: chosen[k] for k in labels if chosen[k] > original[k]}
    report.update(config_sha256=sha(args.config), profile_sha256=sha(args.profile),
                  current_plan_sha256=sha(args.current_plan) if args.current_plan else None,
                  current_waveforms=ar, reference_waveforms=br, scores=scores,
                  terminal_relative_l2=terminals, policy={k: getattr(args, k) for k in
                  ('base_dx', 'target_dx', 'threshold', 'hops', 'work_ratio',
                   'min_cfl_ratio', 'factor', 'fraction')},
                  interpretation='Offline sampled residual ranking and frozen-speed dyadic cell-work proxy; '
                                 'requires a new independent run and audit; not certified error or runtime.')
    # Validate the receipt before writing; do not overwrite an existing file.
    json.dumps(report, allow_nan=False)
    with args.plan.open('x') as stream:
        yaml.safe_dump(plan, stream, sort_keys=False)
    report['plan_sha256'] = sha(args.plan)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
