#!/usr/bin/env python3
"""Read-only qualification of the historical v14 budget trajectory.

A profile must be supplied from the actual budget mesh. The v14 receipt
binds the archived trajectory and log, not the subsequently supplied profile.
This tool never launches a solver or invents missing evidence.
"""
import argparse
import json
from pathlib import Path

from audit_large_network import CASES
from audit_residual_mesh import audit_native, relative_errors
from plan_grid_refinement import load_case, mesh_counts, read_waveforms, sha
from plan_residual_mesh import read_current_counts

V14_AUDIT_SHA = 'ba13b6aa06aef6900ef1b30f046d010adb812b46166fa0dd64b4a99bcf0604d2'


def read_pinned_receipt(path):
    if sha(path) != V14_AUDIT_SHA:
        raise ValueError('v14 audit receipt does not match published SHA-256')
    return json.loads(path.read_text())


def audit_archive(case, source, archived_audit, current_csv, current_profile, reference_csv):
    old = read_pinned_receipt(archived_audit)[case]['long_runs']['budget']
    rel, nv, nl, _, p0, lp = CASES[case]
    config = source / rel
    cfg, vessels, labels, period = load_case(config)
    v11 = json.loads((source/'validation/native-v11-large-audit.json').read_text())[case]
    v12 = json.loads((source/'validation/native-v12-grid-summary.json').read_text())
    fine = next(row for row in v12['runs'] if row[0] == case and row[1] == '002')
    inlet = next(v for v in vessels if v.get('inlet') == 'Q')
    if (len(labels) != nv or sum('outletType' in v for v in vessels) != nl or
            sha(config) != v11['config_sha256'] or
            sha(config.parent / inlet['inlet file']) != v11['inflow_sha256'] or
            sha(reference_csv) != fine[8] or
            sha(current_csv) != old['sha256'] or
            sha(current_csv.with_suffix('.log')) != old['log_sha256']):
        raise ValueError('archived case, trajectory or log provenance mismatch')
    plan = source/f'validation/v13/{case}-budget.yaml'
    counts = read_current_counts(plan, mesh_counts(vessels, .004))
    cycles = v11['grid_4mm']['cycles']
    if fine[3] != cycles or old['cycles'] != cycles:
        raise ValueError('archived cycle count mismatch')
    before, baseline = audit_native(current_csv, current_profile, cfg, vessels,
                                    labels, period, cycles, p0, lp, counts)
    for k in ('cells', 'cycles', 'cell_updates', 'ticks', 'junction_solves', 'junction_reuses'):
        if baseline[k] != old[k]:
            raise ValueError('historical counter mismatch: ' + k)
    if not baseline['mass_pass'] or not baseline['periodic_pass']:
        raise ValueError('historical inventory or periodicity gate failed')
    reference, meta = read_waveforms(reference_csv, labels, period)
    if meta['cycles'] != cycles:
        raise ValueError('reference cycle mismatch')
    errors = relative_errors(before, reference, labels, nl)
    worst = max(errors, key=errors.get)
    return {'case': case, 'archived_audit_sha256': V14_AUDIT_SHA,
            'current_plan_sha256': sha(plan), 'reference_sha256': sha(reference_csv),
            'baseline': baseline, 'worst_channel': worst,
            'worst_relative_l2': errors[worst], 'relative_l2': errors,
            'status': 'already_qualified' if errors[worst] < .01 else 'ready_for_residual_planning',
            'profile_provenance': 'Grid labels/counts checked; v14 did not authenticate the supplied profile.',
            'interpretation': 'Read-only numerical evidence check; no new candidate or clinical validation.'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=sorted(CASES))
    for name in ('archived_audit', 'current_csv', 'current_profile', 'reference_csv'):
        p.add_argument(name, type=Path)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    a = p.parse_args()
    result = audit_archive(a.case, a.source, a.archived_audit, a.current_csv,
                           a.current_profile, a.reference_csv)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
