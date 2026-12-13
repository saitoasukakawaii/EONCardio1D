#!/usr/bin/env python3
"""Independent audit of common-grid affine pressure coupling (SI)."""
import argparse
import bisect
import csv
import json
import math


def audit(path):
    with open(path, newline='') as stream:
        rows = []
        for raw in csv.DictReader(stream):
            if None in raw or any(value is None for value in raw.values()):
                raise ValueError('incomplete CSV row')
            rows.append({k: float(v) for k, v in raw.items()})
    if len(rows) < 100 or rows[0]['t0'] != 0 or rows[-1]['t1'] != .8:
        raise ValueError('expected complete first-cycle trajectory')
    limits = dict(drift_m3=1e-12, balance1_m3=1e-12, balance0_m3=1e-12,
                  port_mismatch_m3=1e-14, moment_mismatch_m3=1e-14,
                  mean_pressure_mismatch_pa=1e-3, work_reconstruction_j=1e-12,
                  static_work_mismatch_j=1e-9)
    m = dict.fromkeys(limits, 0.)
    initial = math.fsum(rows[0][k] for k in ('v1_before', 'v0_before'))
    prev = None
    for r in rows:
        if not all(math.isfinite(v) for v in r.values()):
            raise ValueError('nonfinite record')
        if r['dt'] <= 0 or r['t1'] <= r['t0'] or abs(r['t1']-r['t0']-r['dt']) > 1e-15:
            raise ValueError('invalid time interval')
        if prev and (r['t0'] != prev['t1'] or any(r[f'v{d}_before'] != prev[f'v{d}_after'] for d in (0, 1))):
            raise ValueError('trajectory discontinuity')
        if r['n1'] != r['n0'] or r['n1'] < 2 or r['n1'] != int(r['n1']) or r['rejected'] != int(r['rejected']) or r['rejected'] < 0:
            raise ValueError('invalid shared subgrid')
        dv = [[r[f'dv{d}_{k}'] for k in range(4)] for d in (0, 1)]
        moments = [[r[f'moment{d}_{k}'] for k in range(4)] for d in (0, 1)]
        work = [[r[f'work{d}_{k}'] for k in range(4)] for d in (0, 1)]
        reconstructed = [[r[f'pc{k}']*dv[d][k]+r[f'amplitude{k}']*moments[d][k] for k in range(4)] for d in (0, 1)]
        err = dict(drift_m3=abs(math.fsum((r['v1_after'], r['v0_after'], -initial))),
                   balance1_m3=abs(math.fsum((r['v1_after'], -r['v1_before'], *dv[1]))),
                   balance0_m3=abs(math.fsum((r['v0_after'], -r['v0_before'], *(-x for x in dv[0])))),
                   port_mismatch_m3=max(abs(a-b) for a,b in zip(*dv)),
                   moment_mismatch_m3=max(abs(a-b) for a,b in zip(*moments)),
                   mean_pressure_mismatch_pa=max(abs(r[f'pc{k}']-r[f'p1{k}']) for k in range(4)),
                   work_reconstruction_j=max(abs(work[d][k]-reconstructed[d][k]) for d in (0, 1) for k in range(4)),
                   static_work_mismatch_j=math.fsum(abs(a-b) for a,b in zip(*work)))
        for k,v in err.items(): m[k] = max(m[k],v)
        prev = r
    for k,limit in limits.items():
        if m[k] > limit: raise ValueError(f'{k}: {m[k]} > {limit}')
    m.update(steps=len(rows), substeps=sum(int(r['n1']) for r in rows), rejected=sum(int(r['rejected']) for r in rows))
    return rows,m


def sample(rows, ends, group, k, t):
    i = min(bisect.bisect_left(ends,t),len(rows)-1)
    r = rows[i]
    if group == 'pc':
        # Compare the actual reconstructed pressure at the same physical time,
        # NOT macro centers mislabeled with endpoint timestamps.
        s = 2*(t-r['t0'])/(r['t1']-r['t0'])-1
        return r[f'pc{k}']+s*r[f'amplitude{k}']
    if i == 0: return r[f'{group}{k}']
    w = (t-ends[i-1])/(ends[i]-ends[i-1])
    return (1-w)*rows[i-1][f'{group}{k}']+w*r[f'{group}{k}']


def compare(datasets):
    # Sample away from nominal macro boundaries so different discontinuous
    # pressure polynomials are compared at identical interior phase times.
    grid = [.8*(k+.37)/4000 for k in range(1,4000)]
    ends = [[r['t1'] for r in rows] for rows in datasets]
    result = {}
    for group in ('pc','chamber_p','chamber_v','valve_q','valve_z'):
        diff = [[],[]]
        for k in range(4):
            series = [[sample(rows,t,group,k,x) for x in grid] for rows,t in zip(datasets,ends)]
            for j in range(2):
                den = max(1e-12, math.sqrt(math.fsum(x*x for x in series[j+1])))
                diff[j].append(math.sqrt(math.fsum((a-b)**2 for a,b in zip(series[j],series[j+1])))/den)
        a,b = map(max,diff)
        result[group] = dict(coarse_medium=a, medium_fine=b, ratio=a/max(b,1e-30))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', nargs=3)
    args=parser.parse_args()
    datasets, metrics = zip(*(audit(p) for p in args.csv))
    print(json.dumps(dict(runs=metrics,relative_l2=compare(datasets)),indent=2,allow_nan=False))


if __name__=='__main__': main()
