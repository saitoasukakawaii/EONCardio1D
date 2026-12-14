#!/usr/bin/env python3
"""Preflight and run exactly one new v15/v16 native residual-mesh candidate.

Use the existing accepted baseline and archived fine numerical reference.
Never overwrite or automatically restart an existing run directory.
"""
import argparse
import json
import os
import subprocess
from pathlib import Path

from audit_large_network import CASES
from audit_residual_mesh import prepare, audit_candidate
from plan_grid_refinement import load_case, sha


def fingerprints(args):
    root = args.source
    config = root / CASES[args.case][0]
    _, vessels, _, _ = load_case(config)
    inlet = next(v for v in vessels if v.get('inlet') == 'Q')
    files = {k: getattr(args, k) for k in (
        'current_plan', 'current_csv', 'current_profile', 'reference_csv',
        'proposal_json', 'candidate_plan')}
    files.update(current_log=args.current_csv.with_suffix('.log'),
                 current_exit=args.current_csv.with_suffix('.exit'),
                 config=config, inlet=config.parent / inlet['inlet file'],
                 v11=root/'validation/native-v11-large-audit.json',
                 v12=root/'validation/native-v12-grid-summary.json')
    return {k: sha(v) for k, v in files.items()}


def require_unchanged(args, expected):
    if fingerprints(args) != expected:
        raise ValueError('preflight evidence changed; preserve outputs and inspect manually')


def require_new_run(prepared):
    if max(prepared['errors'].values()) < .01:
        raise ValueError('baseline already passes the 1% numerical gate; no new run needed')


def make_command(executable, args, prepared):
    return [str(executable), str(prepared['config']), '0.004',
            str(prepared['cycles']), str(args.candidate_csv),
            '--balanced', '--strict-junction', '--direct-terminal',
            '--local-time', '2', '--reuse-junctions',
            '--initial-pressure', str(prepared['p0']),
            '--initial-load-pressure', str(prepared['lp']),
            '--mesh-plan', str(args.candidate_plan),
            '--cfl-profile', str(args.candidate_profile)]


def write_json(path, data):
    with path.open('x', encoding='utf-8') as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write('\n')


def run_once(directory, command, report):
    # Exclusive directory creation protects receipts, logs and outputs of
    # previous runs, including partially completed or interrupted runs.
    directory.mkdir()
    write_json(directory/'preflight.json', report)
    with (directory/'candidate.log').open('x', encoding='utf-8') as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                cwd=directory, check=False)
    with (directory/'candidate.exit').open('x', encoding='utf-8') as f:
        f.write(str(result.returncode) + '\n')
    return result.returncode


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=sorted(CASES))
    for name in ('current_plan', 'current_csv', 'current_profile', 'reference_csv',
                 'proposal_json', 'candidate_plan', 'output_dir'):
        p.add_argument(name, type=Path)
    p.add_argument('--source', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--executable', type=Path)
    p.add_argument('--preflight-only', action='store_true')
    args = p.parse_args()
    for key in ('current_plan', 'current_csv', 'current_profile', 'reference_csv',
                'proposal_json', 'candidate_plan', 'output_dir', 'source'):
        setattr(args, key, getattr(args, key).resolve())
    if args.output_dir.exists():
        p.error('output directory already exists; audit it separately, never overwrite it')
    if not args.preflight_only and args.executable is None:
        p.error('--executable is required unless --preflight-only is set')
    args.candidate_csv = args.output_dir/'candidate.csv'
    args.candidate_profile = args.output_dir/'candidate-cfl.csv'
    hashes = fingerprints(args)
    prepared = prepare(args)
    require_unchanged(args, hashes)
    require_new_run(prepared)
    errors = prepared['errors']
    worst = max(errors, key=errors.get)
    report = {'case': args.case, 'input_sha256': hashes,
              'cycles': prepared['cycles'], 'current_counts': prepared['current'],
              'planned_counts': prepared['planned'], 'baseline': prepared['baseline'],
              'worst_channel': worst, 'worst_relative_l2': errors[worst],
              'predicted': prepared['predicted'],
              'interpretation': 'Preflight only; not evidence that the candidate passes.'}
    if args.preflight_only:
        print(json.dumps(report, indent=2, allow_nan=False))
        return 0

    executable = args.executable.resolve(strict=True)
    if not executable.is_file() or not os.access(executable, os.X_OK):
        p.error('native executable is not an executable regular file')
    command = make_command(executable, args, prepared)
    report.update(command=command, executable_sha256=sha(executable))
    require_unchanged(args, hashes)
    code = run_once(args.output_dir, command, report)
    if code != 0:
        print('Native run failed; inspect preserved candidate.log and candidate.exit.')
        return 3
    require_unchanged(args, hashes)
    if sha(executable) != report['executable_sha256']:
        raise ValueError('native executable changed during execution')
    result = audit_candidate(args, prepared)
    require_unchanged(args, hashes)
    write_json(args.output_dir/'audit.json', result)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result['qualified'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
