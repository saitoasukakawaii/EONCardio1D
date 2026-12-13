#!/usr/bin/env python3
"""Audit native RK4-pressure coupling records independently of both solvers."""
import argparse
import bisect
import csv
import json
import math


def audit(path):
    with open(path, newline='') as stream:
        raw = list(csv.DictReader(stream))
    rows = []
    for r in raw:
        if None in r or any(value is None for value in r.values()):
            raise ValueError('incomplete CSV row')
        r = {key: float(value) for key, value in r.items()}
        if not all(math.isfinite(v) for v in r.values()):
            raise ValueError('nonfinite record')
        rows.append(r)
    if len(rows) < 100 or rows[0]['t0'] != 0 or rows[-1]['t1'] != .8:
        raise ValueError('expected complete first-cycle trajectory')
    initial = math.fsum(rows[0][k] for k in ('v1_before', 'v0_before'))
    limits = dict(drift_m3=1e-12, balance1_m3=1e-12, balance0_m3=1e-12,
                  port_mismatch_m3=1e-14, pressure_mismatch_pa=1e-3,
                  static_work_error_j=1e-12, static_work_mismatch_j=1e-9)
    m = dict.fromkeys(limits, 0.)
    previous = None
    for r in rows:
        if r['dt'] <= 0 or r['t1'] <= r['t0'] or abs(r['t1']-r['t0']-r['dt']) > 1e-15:
            raise ValueError('invalid time interval')
        if previous and (r['t0'] != previous['t1'] or any(
                r[f'v{d}_before'] != previous[f'v{d}_after'] for d in (0, 1))):
            raise ValueError('trajectory discontinuity')
        a = [r[f'dv1_{k}'] for k in range(4)]
        b = [r[f'dv0_{k}'] for k in range(4)]
        p = [r[f'pc{k}'] for k in range(4)]
        work = [r[f'work1_{k}'] for k in range(4)]
        error = dict(
            drift_m3=abs(math.fsum((r['v1_after'], r['v0_after'], -initial))),
            balance1_m3=abs(math.fsum((r['v1_after'], -r['v1_before'], *a))),
            balance0_m3=abs(math.fsum((r['v0_after'], -r['v0_before'], *(-x for x in b)))),
            port_mismatch_m3=max(abs(a[k]-b[k]) for k in range(4)),
            pressure_mismatch_pa=max(abs(p[k]-r[f'p1{k}']) for k in range(4)),
            static_work_error_j=max(abs(work[k]-p[k]*a[k]) for k in range(4)),
            static_work_mismatch_j=math.fsum(abs(work[k]-p[k]*b[k]) for k in range(4)))
        for key, value in error.items():
            m[key] = max(m[key], value)
        previous = r
    for key, threshold in limits.items():
        if m[key] > threshold:
            raise ValueError(f'{key}: {m[key]} > {threshold}')
    m.update(steps=len(rows), substeps_1d=sum(int(r['n1']) for r in rows),
             substeps_0d=sum(int(r['n0']) for r in rows),
             rejected=sum(int(r['rejected']) for r in rows), final_time_s=rows[-1]['t1'])
    return rows, m


def interpolate(rows, times, key, grid):
    result = []
    for t in grid:
        i = bisect.bisect_left(times, t)
        if i == 0:
            result.append(rows[0][key])
        elif i >= len(rows):
            result.append(rows[-1][key])
        else:
            w = (t-times[i-1])/(times[i]-times[i-1])
            result.append((1-w)*rows[i-1][key]+w*rows[i][key])
    return result


def compare(datasets):
    grid = [.8*k/4000 for k in range(1, 4001)]
    times = [[r['t1'] for r in rows] for rows in datasets]
    groups = {}
    for group in ('pc', 'chamber_p', 'chamber_v', 'valve_q', 'valve_z'):
        errors = [[], []]
        for k in range(4):
            series = [interpolate(rows, t, f'{group}{k}', grid) for rows, t in zip(datasets, times)]
            for j in range(2):
                num = math.sqrt(math.fsum((a-b)**2 for a, b in zip(series[j], series[j+1])))
                den = max(1e-12, math.sqrt(math.fsum(v*v for v in series[j+1])))
                errors[j].append(num/den)
        coarse, fine = (max(x) for x in errors)
        if fine >= coarse:
            raise ValueError(f'no decreasing refinement difference for {group}')
        groups[group] = dict(coarse_to_fine=coarse, fine_to_finer=fine,
                             ratio=coarse/max(fine, 1e-30))
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', nargs=3, help='0.2, 0.1, 0.05 ms macro caps, one cardiac cycle each')
    args = parser.parse_args()
    datasets, metrics = zip(*(audit(path) for path in args.csv))
    print(json.dumps(dict(runs=metrics, max_channel_relative_l2=compare(datasets)), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
