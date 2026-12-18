"""Run independent balance, shock tracking and load checks against the real CLI."""
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile

from shock_cli import check, exe, fixture, smooth


def run(name, text, *, error=None):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/'case.yaml').write_text(text, encoding='utf8')
        job = subprocess.run([exe, '-i', 'case.yaml'], cwd=work, timeout=90, capture_output=True,
                             text=True, env=dict(os.environ, OMP_NUM_THREADS='1'))
        dest = work/('results-'+name)
        if error:
            check(job.returncode and error in job.stderr, job.stderr)
            check(not (dest/'shock_summary.csv').exists(), 'invalid trial published')
            return
        check(job.returncode == 0, job.stderr)

        def read(label):
            with (dest/f'shock_{label}.csv').open(encoding='utf8') as f:
                rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
            check(all(math.isfinite(v) for row in rows for v in row.values()), 'nonfinite output')
            return rows

        s, = read('summary')
        extra, = read('advanced')
        check(s['max_mass_error'] < 1.e-10*s['volume0'] and s['min_A'] > 0, 'mass / area')
        check(s['low_order_steps'] == 0, 'unexpected whole-step fallback')
        return s, extra, read('cells'), read('wk') if (dest/'shock_wk.csv').exists() else []


def entropy():
    def energy(a, q):
        z = math.sqrt(a/.000314)
        return .5*q*q/a + .000314*20.005*(z-1)**2*(2*z+1)/3

    for right, duration in ((.0001, .04), (.00001, .012)):
        text = fixture('entropy').replace('A: 0.0001}', f'A: {right}}}').replace('Period: 0.04', f'Period: {duration}')
        s, a, y, _ = run('entropy', text)
        before = .25*(energy(.001, 0) + energy(right, 0))
        after = .5/len(y)*sum(energy(v['A'], v['Q']) for v in y)
        check(0 <= a['min_theta'] <= 1 and a['max_entropy_defect'] < 1.e-12, 'entropy budget')
        check(after < before+a['entropy_supply'] and abs(a['entropy_supply']) < 1.e-10, 'mechanical energy')
        print('entropy', .001/right, 'min A, energy drop, min theta, defect', s['min_A'],
              before-after, a['min_theta'], a['max_entropy_defect'])
    # A smooth expansion actually activates the fully discrete correction.
    lines = ['outputDir: results-entropy', 'blood: {rho: 1000, mu: 0}',
             'solver: {scheme: entropy_fct, Period: 0.065, Ccfl: 0.49, cycles: 1}',
             'network:', ' - label: pulse', '   sn: 1', '   tn: 2', '   R0: 0.01',
             '   L: 1', '   E: 15000', '   hR: 0.1', '   M: 60', '   shockRegions:']
    for i in range(60):
        z = ((i+.5)/60-.5)*5
        d = .03*z*math.exp(-3*z*z)
        lines.append(f'    - {{from: {i}, ratio: {(1+d)**4}, u: {4*d}}}')
    _, a, _, _ = run('entropy', '\n'.join(lines))
    check(a['limited']>0 and 0.<a['min_theta']<1. and a['max_entropy_defect']<1.e-14, 'blend activation')
    print('expansion limited, theta, defect', a['limited'], a['min_theta'], a['max_entropy_defect'])
    smooth(entropy=True)
    run('entropy', fixture('entropy').replace('scheme: entropy_fct', 'scheme: entropy_fct, shockTime: ader3'),
        error='entropy_fct needs')


def friction_reference(n, q):
    # Independent half-cell RK4 integration in A, followed by a new
    # subcritical root at each material interface. No Z primitive is used.
    rho, dx, head = 1050., .2/n, 11000.
    cf = -8*math.pi*.004/rho
    for i in range(n):
        r = .004-.001*(i+.5)/n
        a0 = math.pi*r*r
        pe, k = (1250., 500000*.0004/(.75*r)) if i < n//2 else (1000., 72000.)

        def total(a):
            return pe+k*(math.sqrt(a/a0)-1)+.5*rho*(q/a)**2

        def derivative(a):
            return cf*q/(a*(.5*k/rho*math.sqrt(a/a0)-(q/a)**2))

        def march(a):
            h = dx/2
            b = derivative(a)
            c = derivative(a+.5*h*b)
            d = derivative(a+.5*h*c)
            e = derivative(a+h*d)
            return a+h*(b+2*c+2*d+e)/6

        lo, hi = a0, 2*a0
        check(total(lo) < head < total(hi), 'reference branch')
        for _ in range(55):
            m = .5*(lo+hi)
            if total(m) < head:
                lo = m
            else:
                hi = m
        center = march(.5*(lo+hi))
        yield total(center)
        head = total(march(center))


def friction():
    base = fixture('friction')
    for q in (1.e-5, -1.e-5, 0.):
        text = base.replace('Q: 0.00001', f'Q: {q}')
        _, _, y, _ = run('friction', text)
        h = [v['P'] + 525*(v['Q']/v['A'])**2 for v in y]
        dh = max(abs(x-z) for x, z in zip(h, friction_reference(len(y), q)))
        dq = max(abs(v['Q']-q) for v in y)
        check(dh < 1.e-6 and dq < 1.e-13, 'friction equilibrium')
        print('friction', q, 'head drop, max head and Q errors', h[0]-h[-1], dh, dq)
    _, _, y, _ = run('friction', base.replace('inlet: transmissive', 'inlet: Q\n    inletValue: 0.000012'))
    check(max(v['Q'] for v in y[2:20])>1.1e-5, 'steady initialization must allow disturbances')
    run('friction', base.replace('friction_ghr', 'ghr_hll'), error='frictionEquilibrium')


def crossing():
    # With the same wall law and sum A0 conserved, this is an exact
    # single travelling shock in A/A0. Half-height location in each daughter.
    speed = 4*math.sqrt(3.5)/3
    target = speed*.04-.05
    errors = []
    for n in (50, 100, 200):
        text = fixture('crossing').replace('M: 100', f'M: {n}').replace('from: 50', f'from: {n//2}')
        s, a, y, _ = run('crossing', text)
        dx = .1/n
        check(s['junction_solves'] == 2*s['steps'] and s['max_junction_error'] < 1.e-13, 'node ledger')
        check(0<a['causal_splits']<s['junction_solves'] and a['max_index']>1., 'transcritical transition')
        check(abs(a['first_split']-.05/speed) < 2*dx/speed, 'transition time')
        positions = []
        for k, ref in [(1, .00006), (2, .00004)]:
            cells = y[k*n:(k+1)*n]
            ratio = [r['A']/ref for r in cells]
            j = next(i for i in range(n-1) if ratio[i]>=2.5>ratio[i+1])
            positions.append(dx*(j+.5+(ratio[j]-2.5)/(ratio[j]-ratio[j+1])))
        check(abs(positions[0]-positions[1])<1.e-10, 'daughter front mismatch')
        check(abs(y[n]['Q']/(y[n]['Q']+y[2*n]['Q'])-.6)<1.e-9, 'flow fraction')
        err = max(abs(x-target) for x in positions)
        check(err<1.5*dx, 'shock position')
        errors.append(err)
        print('split', n, 'time, counts, absolute front error (m), mass residual',
              a['first_split'], a['causal_splits'], err, s['max_junction_error'])
    check(errors[-1]<errors[0], 'front refinement')
    run('crossing', fixture('crossing').replace('causal_split','bad'), error='shockJunction')


def windkessel():
    # The late-time resistive plateau is obtained independently by solving
    # the compressive Rankine-Hugoniot curve and p=(R1+R2)*Q.
    lo, hi = 1.8, 4.
    for _ in range(60):
        r = .5*(lo+hi)
        u = .6474916652001294-math.sqrt(2/3*(r**1.5-1.8**1.5)*(1/1.8-1/r))
        if 2000*(math.sqrt(r)-1) > 1.5e7*.0001*r*u:
            hi = r
        else:
            lo = r
    pressure = 2000*(math.sqrt(r)-1)
    print('WK independent static plateau (Pa)', pressure)
    for cc in (1.e-11, 1.e-13, 1.e-15):
        text = fixture('stiff-wk').replace('1.0e-13', str(cc))
        s, a, _, rows = run('stiff-wk', text)
        check(len(rows)==2*s['steps'], 'partial or duplicated WK stage')
        pc = time = 0.
        mass = work = 0.
        for j, row in enumerate(rows):
            h, p, q = row['h'], row['p'], row['q']
            time += h
            check(abs(row['time']-time)<1.e-12 and row['stage']==j%2, 'WK stage time')
            check(pc==row['pc0'], 'uncommitted capacitor state')
            new = row['pc']
            mass = max(mass, abs(cc*(new-pc)-h*(q-new/1.e7)))
            check(abs(p-new-5.e6*q)<1.e-6, 'RCR proximal closure')
            loss = h*(5.e6*q*q+new*new/1.e7)+.5*cc*(new-pc)**2
            work = max(work, abs(h*p*q-loss-.5*cc*(new*new-pc*pc)))
            pc = new
        check(mass<1.e-19 and work<1.e-14 and a['max_wk_energy_residual']<1.e-14, 'WK passivity')
        check(abs(p-pressure)<1 and abs(pc-2*pressure/3)<1 and s['max_WK_error']<1.e-18,
              'reflected shock plateau')
        print('WK', cc, 'steps, max h/tau, final Pc, mass and work errors', s['steps'],
              max(row['h'] for row in rows)/(1.e7*cc), pc, mass, work)
    run('stiff-wk', fixture('stiff-wk').replace('Cc: 1.0e-13','Cc: 0'), error='wk3')
    both = fixture('bifurcation').replace('ghr_hll','entropy_fct').replace('wk3,','wk3_implicit,')
    s, a, y, rows = run('bifurcation', both)
    check(len(rows)==4*s['steps'] and s['junction_solves']==2*s['steps'], 'two outlets')
    check(a['max_entropy_defect']<1.e-12 and a['max_wk_energy_residual']<1.e-14,'combined balances')
    check(max(abs(l['Q']-r['Q']) for l,r in zip(y[40:80],y[80:]))<1.e-13,'symmetric outlets')
    print('entropy + two implicit WK outlets, mass residual, WK residual',
          s['max_mass_error'], s['max_WK_error'])


if __name__ == '__main__':
    entropy()
    friction()
    crossing()
    windkessel()
