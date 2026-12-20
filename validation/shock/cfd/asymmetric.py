"""Replay GPU section averages and calibrate a passive asymmetric Y loss model."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess
import zipfile

HERE = Path(__file__).resolve().parent
GEOM = [(30,60,.86,.71), (45,75,.82,.66), (25,50,.80,.73), (50,65,.88,.69),
        (35,70,.84,.68), (40,55,.83,.72), (60,35,.85,.70), (70,45,.81,.74),
        (58,28,.85,.70), (65,45,.81,.74), (35,50,.89,.66), (45,30,.85,.73),
        (50,40,.87,.69), (28,62,.82,.75),
        (55,70,.88,.76), (65,75,.88,.78), (60,75,.89,.79), (70,55,.85,.75),
        (65,60,.85,.80), (60,55,.84,.78), (50,75,.88,.79), (55,65,.86,.78),
        (45,65,.85,.75), (65,45,.86,.78), (70,60,.89,.78), (75,65,.88,.79),
        (60,55,.85,.78), (60,55,.84,.77), (62,55,.84,.78), (60,57,.84,.78)]
HOLDOUT = {4, 5, 12, 13}


def jobs():
    for i in range(6):
        for d in (.0016, .003, .0042):
            yield f'run-{i}-{d}', i, 14, d, .0008, 110000
    for i in range(8):
        for d in (.0016, .0024):
            yield f'fast-{i}-{d}', i, 12, d, .00055, 90000
    for i in (4, 5, 0, 1):
        yield f'grid-{i}', i, 18, .0016, .00103, 135000
    for i in range(6):
        for d in (.0014, .0023):
            yield f'cross-{i}-{d}', i+8, 14, d, .00072, 100000


def write(path, records):
    with path.open('w', encoding='ascii', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(records)


def generate(binary, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, i, R, d, nu, steps in jobs():
        print(name, flush=True)
        p = subprocess.run([binary.resolve(), *map(str, (*GEOM[i], R, d, nu, steps))],
                           capture_output=True, text=True)
        if p.returncode and not (p.returncode == 1 and 'unstable at' in p.stderr):
            raise RuntimeError(p.stderr)
        (directory/(name+'.csv')).write_text(p.stdout, encoding='ascii')


def read_sections(source):
    """Read only the expected snapshot files without extracting a supplied ZIP."""
    if source.is_file():
        with zipfile.ZipFile(source) as archive:
            return reduce_sections(zipfile.Path(archive))
    return reduce_sections(source)


def reduce_sections(directory, cases=None):
    records = []
    for name, i, R, d, nu, steps in jobs() if cases is None else cases:
        path = directory/(name+'.csv')
        lines = list(csv.reader(path.read_text(encoding='ascii').splitlines())) if path.exists() else []
        if len(lines) != 750:
            print('incomplete', name, len(lines))
            continue
        raw = [list(map(float, x)) for x in lines]
        for j, row in enumerate(raw):
            expected = [*GEOM[i], R, d, nu, steps*(51+j//15)//100, j%15//5, j%5]
            if row[:10] != expected or not all(math.isfinite(x) for x in row):
                raise ValueError((name, j, row))
        for window in (0, 1):
            for k in range(15):
                group = raw[375*window+k:375*(window+1):15]
                s, p, u, q = [mean(v[j] for v in group) for j in range(10,14)]
                records.append(dict(case=name, geometry=i, R=R, drho=d, nu=nu, end_step=steps, window=window,
                                    branch=k//5, slab=k%5, s=s, p=p, u=u, mass_flux=q, mach=max(v[14] for v in group)))
    return records


def measure(rows):
    def pipe(j):
        data = [v for v in rows if int(v['branch']) == j]
        if sorted(int(v['slab']) for v in data) != list(range(5)):
            raise ValueError('invalid cross sections')
        R = float(data[0]['R'])
        x = [float(v['s']) for v in data]
        p = [float(v['p']) for v in data]
        X, P = mean(x), mean(p)
        slope = sum((s-X)*(a-P) for s, a in zip(x, p))/sum((s-X)**2 for s in x)
        return P+slope*(2*R-X), mean(float(v['u']) for v in data), mean(float(v['mass_flux']) for v in data)
    p, up, q = pipe(0)
    a, b = pipe(1), pipe(2)
    re = 2*float(rows[0]['R'])*up/float(rows[0]['nu'])
    return re, abs((a[2]+b[2])/q-1), [(2*(p-h)/u**2+(up/u)**2-1, up/u, f/q) for h,u,f in (a,b)]


def extract(path):
    groups = {}
    with path.open(encoding='ascii') as f:
        for row in csv.DictReader(f):
            groups.setdefault(row['case'], [[],[]])[int(row['window'])].append(row)
    records, rejected = [], []
    for name, i, R, d, nu, steps in jobs():
        if name not in groups:
            rejected.append(dict(case=name, reason='incomplete', Re='', mass='', mach='', drift=''))
            continue
        first, last = groups[name]
        if not all((int(z['geometry']), int(z['R']), float(z['drho']), float(z['nu']), int(z['end_step']))
                   == (i, R, d, nu, steps) for z in first+last):
            raise ValueError('case metadata mismatch')
        re0, mass0, prev = measure(first)
        re, mass, legs = measure(last)
        ma = max(float(z['mach']) for z in first+last)
        drift = max(abs(re0/re-1), *(abs(a[0]/b[0]-1) for a,b in zip(prev, legs)))
        mass = max(mass, mass0)
        if not (500 < re < 1300 and ma < .14 and drift < .05 and mass < .01 and
                all(k > 0 and 0 < f < 1 for k, _, f in legs)):
            rejected.append(dict(case=name, reason='quality', Re=re, mass=mass, mach=ma, drift=drift))
            continue
        role = 'mesh' if R == 18 else 'test' if i in HOLDOUT else 'train'
        for j,(k,a,f) in enumerate(legs):
            angle, ratio = GEOM[i][j], GEOM[i][j+2]
            kv = 1+a*a-2*a*math.cos(math.radians(angle))
            records.append(dict(case=name, geometry=i, group=role, branch=j+1, angle=angle, ratio=ratio, Re=re,
                                split=f, velocity_ratio=a, K=k, K_velocity=kv, mass=mass, mach=ma, drift=drift))
    return records, rejected


def basis(r):
    return [1., r['K_velocity'], r['velocity_ratio']**2, (1/r['ratio']-1)**2, 800/r['Re']]


def fit(data):
    """Enumerate active sets of a five-term nonnegative relative least squares fit."""
    train = [r for r in data if r['group'] == 'train']
    if len(train) < 10:
        raise ValueError('incomplete design')
    x = [[v/r['K'] for v in basis(r)] for r in train]
    best, beta = float('inf'), None
    for mask in range(1,32):
        use = [j for j in range(5) if mask & (1 << j)]
        gram = [[sum(r[i]*r[j] for r in x) for j in use]+[sum(r[i] for r in x)] for i in use]
        for i in range(len(use)):
            if gram[i][i] < 1.e-12:
                raise ValueError('singular design')
            gram[i] = [v/gram[i][i] for v in gram[i]]
            for j in range(len(use)):
                if i != j:
                    gram[j] = [a-gram[j][i]*b for a,b in zip(gram[j], gram[i])]
        b = [0.]*5
        for j,g in zip(use, gram):
            b[j] = g[-1]
        cost = sum((sum(v*t for v,t in zip(r,b))-1)**2 for r in x)
        if min(b) >= 0 and cost < best:
            best, beta = cost, b
    if beta is None:
        raise ValueError('no passive solution')
    for r in data:
        r['K_model'] = sum(v*t for v,t in zip(basis(r), beta))
        r['error'] = abs(r['K_model']/r['K']-1)
    return beta


def report(data, rejected):
    beta = fit(data)
    print('lossFit:', [round(x,10) for x in beta])
    print('cases accepted / rejected', len(data)//2, len(rejected))
    print('parent Re', min(r['Re'] for r in data), max(r['Re'] for r in data))
    print('max slab mass mismatch, Mach, drift',*[max(r[k] for r in data) for k in ('mass','mach','drift')])
    for role in ('train', 'test', 'mesh'):
        group = [r for r in data if r['group']==role]
        print(role, len(group)//2, 'MAPE velocity, fitted, worst', mean(abs(r['K_velocity']/r['K']-1) for r in group),
              mean(r['error'] for r in group), max(r['error'] for r in group))
    return beta


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--binary', type=Path, help='compiled asymmetric CUDA executable')
    parser.add_argument('--raw', type=Path, help='directory or ZIP with per-case snapshots')
    parser.add_argument('--output', type=Path, help='output directory for regenerated tables')
    args = parser.parse_args()
    if args.binary:
        if not args.raw or args.raw.is_file():
            parser.error('specify a directory with --raw for generated snapshots')
        generate(args.binary, args.raw)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
    path = HERE/'asymmetric_sections.csv'
    if args.raw:
        if not args.output:
            parser.error('specify --output for reduced sections')
        path = args.output/path.name
        write(path, read_sections(args.raw))
    records, rejected = extract(path)
    report(records, rejected)
    if args.output:
        write(args.output/'asymmetric_fit.csv',records)
        write(args.output/'asymmetric_excluded.csv',rejected)
