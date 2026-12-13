#!/usr/bin/env python3
"""Independent Boileau 2015 section 4.1 / Table II / Eq. 15 audit.

Input: raw spatial cell profiles from boileau-single-pulse. No solver imports.
Preserves unsuccessful coarse-grid and legacy limiter runs.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

A0 = math.pi * .01**2
RHO = 1050.
BETA = 400000. * .0015 / (.75 * .01)
C0 = math.sqrt(BETA / (2 * RHO))
PPEAK = RHO * C0 * 1e-6 / A0
TIMES = (.1, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.8)


def audit(path, cells, mu):
    data = path.read_bytes()
    groups = [[] for _ in TIMES]
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            t, x, a, q, p = (float(row[k]) for k in ('t', 'x', 'area_m2', 'flow_m3_s', 'pressure_pa'))
            if not all(map(math.isfinite, (t, x, a, q, p))) or a <= 0.:
                raise ValueError(f'{path}: invalid physical data')
            i = min(range(len(TIMES)), key=lambda i: abs(t-TIMES[i]))
            if abs(t-TIMES[i]) > 1e-12:
                raise ValueError(f'{path}: unexpected sampling time')
            j = len(groups[i])
            if abs(x-(j+.5)*10/cells) > 1e-12:
                raise ValueError(f'{path}: invalid cell ordering')
            if abs(p-BETA*(math.sqrt(a/A0)-1)) > 1e-9:
                raise ValueError(f'{path}: wall law mismatch')
            groups[i].append((x, p, q))
    if any(len(g) != cells for g in groups):
        raise ValueError(f'{path}: incomplete spatial profiles')
    damping = 11 * math.pi * mu / (RHO*C0*A0)
    profiles = []
    for t, g in zip(TIMES[:-1], groups[:-1]):
        x, p, q = max(g, key=lambda row: row[1])
        expected = math.exp(-damping*x)
        profiles.append(dict(time_s=t, peak_x_m=x, normalized_peak=p/PPEAK,
                             predicted_normalized_peak=expected,
                             relative_peak_error=abs(p/PPEAK/expected-1),
                             position_error_m=abs(x-C0*(t-.05))))
    xs = [p['peak_x_m'] for p in profiles]
    ts = TIMES[:-1]
    tm, xm = sum(ts)/len(ts), sum(xs)/len(xs)
    velocity = sum((t-tm)*(x-xm) for t, x in zip(ts, xs))/sum((t-tm)**2 for t in ts)
    return dict(sha256=hashlib.sha256(data).hexdigest(), cells=cells, viscosity_pa_s=mu,
                peak_wave_speed_m_s=velocity, speed_relative_error=abs(velocity/C0-1),
                max_peak_error=max(p['relative_peak_error'] for p in profiles),
                late_residual_normalized=max(abs(p) for _, p, _ in groups[-1])/PPEAK,
                profiles=profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    records = {}
    for method, prefix, sizes in [('legacy','pulse',[1000,2000,4000]),('mc','mc',[1000,2000,4000,8000])]:
        for n in sizes:
            for mu in ('0','0.004'):
                key = f'{method}-{n}-{mu}'
                records[key] = audit(args.directory/f'{prefix}-{n}-{mu}.csv', n, float(mu))
    # Apply the published inviscid peak-loss level to our independent linear
    # analytical incident peak; viscous tolerance is our own numerical gate.
    inv, vis = records['mc-8000-0'], records['mc-8000-0.004']
    if inv['max_peak_error'] >= .009 or vis['max_peak_error'] >= .01:
        raise ValueError('finest-grid peak acceptance failed')
    if inv['speed_relative_error'] >= .005 or vis['speed_relative_error'] >= .005:
        raise ValueError('wave speed acceptance failed')
    if inv['late_residual_normalized'] >= 1e-5:
        raise ValueError('inviscid outlet reflection acceptance failed')
    for mu in ('0','0.004'):
        errors = [records[f'mc-{n}-{mu}']['max_peak_error'] for n in (1000,2000,4000,8000)]
        if any(b>=a for a,b in zip(errors,errors[1:])):
            raise ValueError('MC refinement did not reduce peak error')
    print(json.dumps(dict(source='10.1002/cnm.2732 section 4.1, Table II, equations 14-15',
                          c0_m_s=C0, linear_incident_peak_pa=PPEAK,
                          records=records, finest_grid_accepted=True), indent=2, allow_nan=False))

if __name__ == '__main__':
    main()
