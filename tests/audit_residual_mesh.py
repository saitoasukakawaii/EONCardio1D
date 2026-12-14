#!/usr/bin/env python3
"""Independently audit a v15 residual-correction proposal and new native run.

The archived 2 mm numerical trajectory is not an exact or clinical reference.
The supplied baseline/profile must be from the same physical case; hashes bind
the inputs, but do not authenticate the provenance of external archives.
"""
import argparse
import json
import math
import re
import shlex
from pathlib import Path

from audit_large_network import CASES, audit
from audit_lts_v14 import receipt
from plan_cfl_budget import read_profile
from plan_grid_refinement import load_case, mesh_counts, read_waveforms, sha
from plan_residual_mesh import read_current_counts


def relative_errors(waves, reference, labels, outlets):
    vessel_channels = {k + '_mid_' + f for k in labels for f in ('p', 'q', 'area')}
    load_channels = {'load%d_%s' % (i, f) for i in range(outlets) for f in ('pc', 'q')}
    expected = vessel_channels | load_channels
    if not expected or set(waves) != expected or set(reference) != expected:
        raise ValueError('unexpected or missing waveform channels')
    result = {}
    for k in sorted(expected):
        a, b = waves[k], reference[k]
        if len(a) != 200 or len(b) != 200:
            raise ValueError('incomplete phase-matched waveform')
        d = math.hypot(*(float(x)-float(y) for x, y in zip(a, b)))
        norm = math.hypot(*(float(y) for y in b))
        result[k] = d / max(norm, 1e-30)
        if not math.isfinite(result[k]):
            raise ValueError('nonfinite waveform difference')
    return result


def close(a, b):
    return (type(a) in (int, float) and type(b) in (int, float)
            and math.isfinite(a) and math.isfinite(b)
            and math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0))


def independent_work(counts, current, limits):
    # Fixed native v14 benchmark policy: macro = 2 min(dt), local CFL = .5 dt.
    # Reconstruct the dyadic powers directly, without calling either planner.
    if not counts or not (set(counts) == set(current) == set(limits)):
        raise ValueError('incompatible count/CFL maps')
    # Match the planner's multiply-then-divide floating-point convention at
    # discontinuous dyadic boundaries, not its implementation.
    dt = {k: limits[k] * current[k] / counts[k] for k in counts}
    floor = min(dt.values())
    if not math.isfinite(floor) or floor <= 0:
        raise ValueError('invalid predicted CFL')
    macro = 2 * floor
    ticks = {}
    for k, value in dt.items():
        if not math.isfinite(value) or value <= 0 or value * .5 == 0:
            raise ValueError('invalid local CFL')
        n = 1
        while macro / n > .5 * value:
            n *= 2
        ticks[k] = n
    work = sum(counts[k] * ticks[k] for k in counts) / macro
    if not math.isfinite(work):
        raise ValueError('nonfinite predicted work')
    return floor, work


def check_plan(proposal, current, planned, target, limits, errors, labels, outlets):
    policy = proposal['policy']
    if any(policy.get(k) != v for k, v in
           {'base_dx': .004, 'target_dx': .002, 'factor': 2., 'fraction': .5}.items()):
        raise ValueError('unsupported policy for this benchmark audit')
    ratio, cfl_ratio = policy['work_ratio'], policy['min_cfl_ratio']
    if not (math.isfinite(ratio) and ratio >= 1 and math.isfinite(cfl_ratio)
            and 0 < cfl_ratio <= 1):
        raise ValueError('invalid budget policy')
    if not (set(current) == set(planned) == set(target) == set(limits) == set(labels)):
        raise ValueError('incompatible mesh labels')
    if any(type(current[k]) is not int or type(planned[k]) is not int or
           type(target[k]) is not int or not 4 <= current[k] <= planned[k] <= target[k] <= 100000
           for k in labels):
        raise ValueError('coarsened or out-of-target mesh')
    if (proposal['current_counts'] != current or proposal['planned_counts'] != planned):
        raise ValueError('plan counts disagree with proposal')
    scores = {k: max(errors[k + '_mid_' + f] for f in ('p', 'q', 'area')) for k in labels}
    terminals = {'load%d_%s' % (i, f): errors['load%d_%s' % (i, f)]
                 for i in range(outlets) for f in ('pc', 'q')}
    for key, expected in (('scores', scores), ('terminal_relative_l2', terminals)):
        actual = proposal[key]
        if set(actual) != set(expected) or any(not close(actual[k], v) for k, v in expected.items()):
            raise ValueError('proposal residuals disagree: ' + key)
    base_dt, base_work = independent_work(current, current, limits)
    plan_dt, plan_work = independent_work(planned, current, limits)
    cap, floor = ratio * base_work, cfl_ratio * base_dt
    for key, v in (('max_predicted_dyadic_work', cap), ('min_predicted_cfl_s', floor)):
        if not close(proposal[key], v):
            raise ValueError('proposal budget disagrees: ' + key)
    for name, dt, work in (('current', base_dt, base_work), ('planned', plan_dt, plan_work)):
        if not (close(proposal[name]['predicted_min_cfl_s'], dt) and
                close(proposal[name]['dyadic_cell_updates_per_s'], work)):
            raise ValueError('proposal work estimate disagrees: ' + name)
    if (plan_dt < floor and not close(plan_dt, floor)) or (plan_work > cap and not close(plan_work, cap)):
        raise ValueError('proposal exceeds independently reconstructed budget')
    return {'predicted_cfl_ratio': plan_dt/base_dt, 'predicted_work_ratio': plan_work/base_work}


def verify_mesh_log(text, labels, counts, outlets, pressure):
    expected = (len(labels), sum(counts.values()), outlets)
    rows = re.findall(r'^vessels=(\d+) cells=(\d+) outlets=(\d+) well_balanced=1 strict_junction=1 direct_terminal=1$', text, re.M)
    if len(rows) != 1 or tuple(map(int, rows[0])) != expected:
        raise ValueError('native topology/mode receipt mismatch')
    mesh = [shlex.split(s) for s in text.splitlines() if s.startswith('mesh_cells ')]
    if mesh != [['mesh_cells', k, str(counts[k])] for k in labels]:
        raise ValueError('native per-vessel mesh receipt mismatch')
    init = re.findall(r'^initial_pressure_pa=([\d.eE+-]+) initial_inventory_m3=([\d.eE+-]+)$', text, re.M)
    if len(init) != 1 or float(init[0][0]) != pressure:
        raise ValueError('native initial-pressure receipt mismatch')
    return float(init[0][1])


def audit_native(raw, profile, cfg, vessels, labels, period, cycles, p0, lp, counts):
    _, ledger = audit(raw, cfg, .004, period, cycles, p0, lp, True, mesh_plan=counts)
    waves, meta = read_waveforms(raw, labels, period, periodic_tol=float('inf'))
    outlets = sum('outletType' in v for v in vessels)
    log_inventory = verify_mesh_log(raw.with_suffix('.log').read_text(), labels, counts, outlets, p0)
    if not close(log_inventory, ledger['initial_inventory_m3']):
        raise ValueError('native initial inventory receipt mismatch')
    nodes = len({v['sn'] for v in vessels} & {v['tn'] for v in vessels})
    run = receipt(raw, sum(counts.values()), nodes, cycles)
    run.update(ledger, periodic_two_comparisons=meta['periodic'],
               periodic_pass=all(x['error'] < .001 for x in meta['periodic']),
               sampled_min_cfl_s=min(read_profile(profile, counts).values()),
               profile_sha256=sha(profile))
    return waves, run


def prepare(args):
    """Check the archived evidence and proposal before starting a new run."""
    root = args.source
    rel, nv, nl, _, p0, lp = CASES[args.case]
    config = root / rel
    cfg, vessels, labels, period = load_case(config)
    v11 = json.loads((root/'validation/native-v11-large-audit.json').read_text())[args.case]
    v12 = json.loads((root/'validation/native-v12-grid-summary.json').read_text())
    inlet = next(v for v in vessels if v.get('inlet') == 'Q')
    fine = next(row for row in v12['runs'] if row[0] == args.case and row[1] == '002')
    cycles = v11['grid_4mm']['cycles']
    if (len(labels) != nv or sum('outletType' in v for v in vessels) != nl or
            sha(config) != v11['config_sha256'] or
            sha(config.parent / inlet['inlet file']) != v11['inflow_sha256'] or
            sha(args.reference_csv) != fine[8] or fine[3] != cycles):
        raise ValueError('archived case/reference provenance mismatch')
    proposal = json.loads(args.proposal_json.read_text())
    for key, path in (('config_sha256', config), ('current_plan_sha256', args.current_plan),
                      ('profile_sha256', args.current_profile), ('plan_sha256', args.candidate_plan)):
        if proposal[key] != sha(path):
            raise ValueError('proposal file checksum mismatch: ' + key)
    for key, path in (('current_waveforms', args.current_csv), ('reference_waveforms', args.reference_csv)):
        if proposal[key]['sha256'] != sha(path):
            raise ValueError('proposal trajectory checksum mismatch: ' + key)
    original = mesh_counts(vessels, .004)
    current = read_current_counts(args.current_plan, original)
    planned = read_current_counts(args.candidate_plan, original)
    if current == planned:
        raise ValueError('no new refinement to validate; do not repeat an identical run')
    target = {k: max(current[k], n) for k, n in mesh_counts(vessels, .002).items()}
    reference, ref_meta = read_waveforms(args.reference_csv, labels, period)
    if ref_meta['cycles'] != cycles:
        raise ValueError('reference cycle mismatch')
    before, baseline = audit_native(args.current_csv, args.current_profile, cfg, vessels,
                                    labels, period, cycles, p0, lp, current)
    if not baseline['mass_pass'] or not baseline['periodic_pass']:
        raise ValueError('baseline is not qualified for residual ranking')
    errors = relative_errors(before, reference, labels, nl)
    predicted = check_plan(proposal, current, planned, target, read_profile(args.current_profile, current),
                           errors, labels, nl)
    return dict(config=config, cfg=cfg, vessels=vessels, labels=labels, period=period,
                cycles=cycles, p0=p0, lp=lp, outlets=nl, current=current, planned=planned,
                reference=reference, baseline=baseline, errors=errors, predicted=predicted,
                policy=proposal['policy'])


def audit_candidate(args, prepared):
    config, cfg, vessels, labels, period, cycles, p0, lp, nl, planned, reference, baseline, errors, predicted, policy = (
        prepared[k] for k in ('config', 'cfg', 'vessels', 'labels', 'period', 'cycles', 'p0', 'lp',
                              'outlets', 'planned', 'reference', 'baseline', 'errors', 'predicted', 'policy'))
    after, candidate = audit_native(args.candidate_csv, args.candidate_profile, cfg, vessels,
                                    labels, period, cycles, p0, lp, planned)
    new_errors = relative_errors(after, reference, labels, nl)
    worst_before, worst_after = max(errors, key=errors.get), max(new_errors, key=new_errors.get)
    actual_work = candidate['cell_updates']/baseline['cell_updates']
    actual_cfl = candidate['sampled_min_cfl_s']/baseline['sampled_min_cfl_s']
    gates = {'independent_inventory': candidate['mass_pass'],
             'sampled_periodicity': candidate['periodic_pass'],
             'grid_1_percent': new_errors[worst_after] < .01,
             'measured_cell_work_budget': actual_work <= policy['work_ratio'],
             'sampled_cfl_floor': actual_cfl >= policy['min_cfl_ratio']}
    report = {'case': args.case, 'proposal_sha256': sha(args.proposal_json),
              'config_sha256': sha(config), 'reference_sha256': sha(args.reference_csv),
              'current_plan_sha256': sha(args.current_plan), 'candidate_plan_sha256': sha(args.candidate_plan),
              'current': baseline, 'candidate': candidate, 'predicted': predicted,
              'measured_cell_work_ratio': actual_work, 'sampled_cfl_ratio': actual_cfl,
              'before_relative_l2': errors, 'after_relative_l2': new_errors,
              'worst_before': worst_before, 'worst_after': worst_after, 'gates': gates,
              'qualified': all(gates.values()),
              'interpretation': 'Comparison to archived numerical reference; sampled CFL and cell work are not a stability proof or wall-clock speedup.'}
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=sorted(CASES))
    for name in ('current_plan', 'current_csv', 'current_profile', 'reference_csv',
                 'proposal_json', 'candidate_plan', 'candidate_csv', 'candidate_profile'):
        p.add_argument(name, type=Path)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    args = p.parse_args()
    report = audit_candidate(args, prepare(args))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report['qualified'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
