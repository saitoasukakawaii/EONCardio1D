"""Reconstruct static head at the two core boundaries and fit the extra viscous term."""
import argparse
import csv
import itertools
import math
from pathlib import Path
from statistics import mean
import subprocess

HERE = Path(__file__).resolve().parent
HEADER = 'angle,R,r_ratio,drho,nu,step,leg,slab,s,p,u,mass_flux,peak_mach'
HOLDOUT = {45, 70}


def regenerate(binary, dest):
    jobs = list(itertools.product((35, 45, 60, 70, 80, 90), (5,), (.8, .9), (.006, .015, .024), (5500,)))
    jobs.extend((70, 7.5, .8, d/2.25, 12000) for d in (.006, .015, .024))
    jobs.append((70, 10, .8, .00375, 22000))
    lines = [HEADER]
    for job in jobs:
        print('D3Q19', job, flush=True)
        out = subprocess.check_output([str(binary.resolve()), *map(str, job)], text=True)
        if len(out.splitlines()) != 30:
            raise ValueError('incomplete section output')
        lines.extend(out.splitlines())
    dest.write_bytes(('\n'.join(lines)+'\n').encode('ascii'))


def extract(path):
    groups = {}
    with path.open(encoding='ascii') as f:
        for row in csv.DictReader(f):
            a, R, ratio, dr, nu, step, leg, slab, s, p, u, q, ma = map(float, row.values())
            key = a, R, ratio, dr, nu
            data = groups.setdefault(key, {}).setdefault(step, [[], [], []])
            data[int(leg)].append((slab, s, p, u, q, ma))
    for (a, R, ratio, dr, nu), runs in sorted(groups.items()):
        if len(runs) != 2:
            raise ValueError('missing steady-state check')

        def pipe(data):
            bins, x, y, speed, flow, mach = zip(*sorted(data))
            if bins != tuple(range(5)):
                raise ValueError('invalid sampling sections')
            x0, y0 = mean(x), mean(y)
            grad = sum((b-x0)*(c-y0) for b, c in zip(x, y))/sum((b-x0)**2 for b in x)
            return y0+grad*(2*R-x0), mean(speed), mean(flow), max(mach)

        def measure(branches):
            p, u, q, mach = pipe(branches[0])
            right, left = map(pipe, branches[1:])
            if max(abs(x-y) for x, y in zip(right, left)) > 1.e-9:
                raise ValueError('lost mirror symmetry')
            h, v, f, _ = right
            # Mechanical head convention in the solver. rho_ref = 1 in lattice units.
            K = 2*(p-h)/v**2+(u/v)**2-1
            return K, u/v, 2*R*ratio*v/nu, abs(2*f/q-1), mach

        old = measure(runs[min(runs)])[0]
        k, speed, re, mass, ma = measure(runs[max(runs)])
        drift = abs(old/k-1)
        if not (0 < k and re > 0 and mass < .025 and ma < .12 and drift < .001):
            raise ValueError(('invalid steady CFD diagnostics', a, R, dr, k, mass, ma, drift))
        group = 'mesh' if R != 5 else 'test' if a in HOLDOUT else 'train'
        c = math.cos(math.radians(a))
        yield dict(group=group, angle=a, radius=R, ratio=ratio, drho=dr, Re=re, K=k,
                   K_velocity=1+speed**2-2*speed*c, mass_mismatch=mass, mach=ma, drift=drift)


def basis(row):
    return [x/row['Re'] for x in (1, math.cos(math.radians(row['angle'])), row['ratio']-.75)]


def fit(data):
    # Relative least squares, three parameters. Fail on nonpassive or rank-deficient fits.
    mat = [[0.]*4 for _ in range(3)]
    for r in data:
        if r['group'] != 'train':
            continue
        x = basis(r)
        for i, v in enumerate(x):
            for j, w in enumerate(x+[r['K']-r['K_velocity']]):
                mat[i][j] += v*w/r['K']**2
    for i in range(3):
        if mat[i][i] < 1.e-14:
            raise ValueError('singular geometry design')
        mat[i] = [x/mat[i][i] for x in mat[i]]
        for j in range(3):
            if j != i:
                mat[j] = [v-mat[j][i]*w for v, w in zip(mat[j], mat[i])]
    beta = [r[-1] for r in mat]
    if not all(math.isfinite(x) and x >= 0 for x in beta):
        raise ValueError('coefficient outside passive model')
    for r in data:
        r['prediction'] = r['K_velocity']+sum(x*y for x, y in zip(basis(r), beta))
        r['rel_error'] = abs(r['prediction']/r['K']-1)
    return beta


def report(data):
    beta = fit(data)
    print('lossFit:', [round(x, 9) for x in beta])
    for g in ('train', 'test', 'mesh'):
        sample = [r for r in data if r['group'] == g]
        print(g, len(sample), 'MAPE original, fitted, worst fitted',
              mean(abs(r['K_velocity']/r['K']-1) for r in sample),
              mean(r['rel_error'] for r in sample), max(r['rel_error'] for r in sample))
    print('Re', min(r['Re'] for r in data), max(r['Re'] for r in data),
          'max mass mismatch, peak Mach, K drift', *(max(r[k] for r in data)
                                                      for k in ('mass_mismatch', 'mach', 'drift')))
    return beta


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--sections', type=Path, default=HERE/'sections.csv')
    parser.add_argument('--generate', type=Path, help='path to compiled y_branch executable')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.generate:
        regenerate(args.generate, args.sections)
    records = list(extract(args.sections))
    report(records)
    if args.output:
        with args.output.open('w', encoding='ascii', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=records[0], lineterminator='\n')
            writer.writeheader()
            writer.writerows(records)
