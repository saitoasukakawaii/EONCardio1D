#!/usr/bin/env python3
"""Independently audit the synthetic native 0D-1D CSV, without solver code."""
import argparse
import csv
import json
import math


def audit(path):
    with open(path, newline='') as stream:
        rows = [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]
    if len(rows) < 100:
        raise ValueError('incomplete native trajectory')
    initial = math.fsum(rows[0][key] for key in ('v1_before', 'v0_before'))
    metrics = dict(steps=len(rows), substeps=0, rejected=0,
                   final_time_s=rows[-1]['t1'], initial_volume_m3=initial,
                   max_drift_m3=0., max_1d_balance_m3=0., max_0d_balance_m3=0.,
                   max_port_volume_error_m3=0., max_pressure_residual_pa=0.,
                   max_port_work_error_j=0., max_work_mismatch_j=0.)
    prev = None
    for r in rows:
        if not all(math.isfinite(value) for value in r.values()):
            raise ValueError('nonfinite evidence')
        if r['dt'] <= 0 or r['t1'] <= r['t0'] or abs(r['t1']-r['t0']-r['dt']) > 1e-15:
            raise ValueError('invalid time interval')
        if prev is not None and (r['t0'] != prev['t1'] or r['v1_before'] != prev['v1_after']
                                 or r['v0_before'] != prev['v0_after']):
            raise ValueError('trajectory discontinuity')
        if r['substeps'] < 1 or r['substeps'] != int(r['substeps']) or r['rejected'] < 0:
            raise ValueError('invalid step counters')
        metrics['substeps'] += int(r['substeps'])
        metrics['rejected'] += int(r['rejected'])
        dv = [r[f'dv{k}'] for k in range(4)]
        out = math.fsum(dv)
        errors = {
            'max_drift_m3': abs(math.fsum([r['v1_after'], r['v0_after'], -initial])),
            'max_1d_balance_m3': abs(math.fsum([r['v1_after'], -r['v1_before'], out])),
            'max_0d_balance_m3': abs(math.fsum([r['v0_after'], -r['v0_before'], -out])),
            'max_port_volume_error_m3': max(abs(dv[k]-r['dt']*r[f'q{k}']) for k in range(4)),
            'max_pressure_residual_pa': max(abs(r[f'p1{k}']-r[f'p0{k}']) for k in range(4)),
            'max_port_work_error_j': max(abs(r[f'work{k}']-r[f'p1{k}']*dv[k]) for k in range(4)),
            'max_work_mismatch_j': math.fsum(abs(r[f'work{k}']-r[f'p0{k}']*dv[k]) for k in range(4)),
        }
        for key, value in errors.items():
            metrics[key] = max(metrics[key], value)
        prev = r
    if rows[0]['t0'] != 0 or metrics['final_time_s'] != 1.6 or metrics['substeps'] <= metrics['steps']:
        raise ValueError('two-cycle subcycling benchmark not covered')
    limits = dict(max_drift_m3=1e-12, max_1d_balance_m3=1e-10, max_0d_balance_m3=1e-10,
                  max_port_volume_error_m3=1e-16, max_pressure_residual_pa=1e-4,
                  max_port_work_error_j=1e-12, max_work_mismatch_j=1e-9)
    for key, limit in limits.items():
        if metrics[key] > limit:
            raise ValueError(f'{key}: {metrics[key]} > {limit}')
    return rows, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('serial')
    parser.add_argument('--parallel')
    args = parser.parse_args()
    serial, metrics = audit(args.serial)
    result = {'serial': metrics}
    if args.parallel:
        parallel, result['parallel'] = audit(args.parallel)
        if len(serial) != len(parallel):
            raise ValueError('serial and parallel time grids differ')
        # Same compiler, strict FP, fixed team, same initial configuration.
        # Require bitwise-equivalent exported numerical values, not just norms.
        if serial != parallel:
            raise ValueError('serial and parallel trajectories differ')
        result['serial_parallel_exact'] = True
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
