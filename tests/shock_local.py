"""Independent CLI checks for the local entropy, shooting, geometry and closed-loop paths."""
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile

from shock_cli import exe, check, fixture
from shock_network import taper, run


def rows(root, name):
    with (root/(name+'.csv')).open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            r = {k: float(v) for k, v in row.items()}
            check(all(math.isfinite(v) for v in r.values()), name)
            yield r


def simulate(name, text=None, audit=None, timeout=90):
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        (root/'in.yaml').write_text(text or fixture(name), encoding='utf8')
        r = subprocess.run([exe, '-i', 'in.yaml'], cwd=work, text=True, capture_output=True,
                           env=dict(os.environ, OMP_NUM_THREADS='1'), timeout=timeout)
        check(r.returncode == 0, r.stderr)
        dest = root/('results-'+name)
        s, = rows(dest, 'shock_summary')
        check(s['min_A'] > 0 and s['max_mass_error'] < 1.e-10*s['volume0'], s)
        cells = list(rows(dest, 'shock_cells'))
        if audit:
            return audit(dest, s, cells)
        return s, cells


def ledger(root, s, cells):
    meta, = rows(root, 'cell_summary')
    last, shared = {}, {}
    defect = drag = supply = 0.
    count = 0
    vein = root.name in ('results-J3-cell','results-J3-patch')
    for r in rows(root, 'cell_entropy'):
        step, v, j = r['step'], r['vessel'], r['j']
        key = v, j
        # Integrate the wall pressure directly, independent of solver entropy routines.
        if vein:
            a0, k, pe = (.00011, 5., 1333.22) if j < 60 else (.00013, 50., 666.61)
        elif v == 0:
            a0, k, pe = (.0001, 2000., 0.) if j < 60 else (.000085, 2800., 65.)
        elif v == 1:
            radius = .004-.0005*(j+.5)/80
            a0, k, pe = math.pi*radius**2, 19500*.0004/(.75*radius), 50.
        else:
            a0, k, pe = math.pi*.0032**2, 3200., -20.
        z = r['A']/a0
        primitive = ((z**11-1)/11+2*(1/math.sqrt(z)-1)) if vein else (2*(z**1.5-1)/3-(z-1))
        eta = (525 if vein else 500)*r['Q']**2/r['A']+a0*k*primitive+pe*(r['A']-a0)
        check(abs(eta-r['eta1']) < 2.e-13, 'wall energy')
        check(step == 1 + count//len(cells) and r['A'] > 0, 'time or area')
        if key in last:
            old = last[key]
            check(old['step']+1 == step and old['eta1'] == r['eta0'], 'broken energy history')
            check(r['A'] >= .001*old['A'], 'positivity bound')
        if j:
            check(shared[v] == (r['Gleft'], r['thetaL']), 'non-shared face correction')
        check(0 <= r['thetaL'] <= 1 and 0 <= r['thetaR'] <= 1, 'limiter')
        shared[v] = r['Gright'], r['thetaR']
        left = r['dt']*(r['Gright']-r['Gleft'])
        supply -= left
        drag += r['drag_J']
        defect = max(defect, r['dx']*(r['eta1']-r['eta0']) + left + r['drag_J'])
        last[key] = r
        count += 1
    check(count == meta['checks'] == len(cells)*s['steps'] and len(last) == len(cells), 'ledger length')
    check(all(last[x['vessel'], x['j']]['A'] == x['A'] for x in cells), 'uncommitted ledger')
    check(defect < 1.e-14 and meta['limited_faces'] > 0 and drag >= 0, 'cell entropy or limiter')
    if len(shared) > 1:
        loss = sum(x['weight']*x['q']*x['dp'] for x in rows(root, 'shock_nodes'))
        check(loss > 0 and drag > 0 and abs(supply+loss) < 1.e-12, 'junction power')
    print('ledger', count, 'max defect [J]', defect, 'min A', s['min_A'], 'limited', meta['limited_faces'])
    return cells


def entropy():
    simulate('cell-network', audit=ledger)
    y = simulate('J3-cell', audit=ledger)
    a0, star, exact = .000099, .00018074580009349496, .0203656
    normalized = [(c['A']-a0)/(star-a0) for c in y]
    values = [v for c, v in zip(y, normalized) if abs(c['x']-exact) < .01]
    overshoot = max(0, max(values)-1, -min(values))
    j = next(i for i, v in enumerate(normalized) if v >= .5)
    x = y[j-1]['x']+.001*(.5-normalized[j-1])/(normalized[j]-normalized[j-1])
    check(overshoot < .0001 and abs(x-exact) < .00015, 'J3 oscillation or phase error')
    print('J3 overshoot fraction, half-height [m]', overshoot, x)
    taper('cell_entropy')


def tail_pressure(x):
    # Exact integrated friction invariant for this uniform artery, r=A/A0.
    def root(fn, target, lo, hi):
        increasing = fn(hi) > fn(lo)
        check(min(fn(lo), fn(hi)) < target < max(fn(lo), fn(hi)), 'unbracketed test')
        for _ in range(80):
            mid = .5*(lo+hi)
            if (fn(mid) < target) == increasing:
                lo = mid
            else:
                hi = mid
        return .5*(lo+hi)

    def head(r):
        return 2000*(math.sqrt(r)-1)+500/r**2

    def momentum(r):
        return 1/r + 2*r**1.5/3

    def march(r, length, fast):
        def z(a):
            return a**2.5/2.5-math.log(a)
        return root(z, z(r)-8*math.pi*.001/1000*length/.0001, *((.01, 1) if fast else (1, 8)))

    before = march(root(head, 1000, .01, 1), x, True)
    after = root(momentum, momentum(before), 1, 8)
    check(head(after) < head(before), 'inadmissible reference jump')
    return head(march(after, .2-x, False))


def locations():
    def audit(root, s, cells):
        loc, = rows(root, 'shock_locations')
        check(s['low_order_steps'] == 0 and s['retries'] == 0, 'balance')
        return loc, cells

    for jump in (False, True):
        name = 'auto-jump' if jump else 'auto-sonic'
        base = fixture(name)
        err = []
        for n, x, sign in ((50, .12, 1), (100, .12, 1), (200, .12, 1), (100, .143, 1),
                           (100, .08, 1), (100, .12, -1)):
            text = base.replace('M: 100', 'M: '+str(n))
            if jump:
                text = text.replace('709.6270026722553', str(tail_pressure(x)))
                target = x if sign > 0 else .2-x
            else:
                target = x if sign > 0 else .2-x
                text = text.replace('4748.672587712817', str(50000*target-sign*80*math.pi))
            if sign < 0:
                text = text.replace('Q: 0.0001', 'Q: -0.0001')
            loc, y = simulate(name, text, audit)
            dx = .2/n
            delta = abs(loc['root_m']-target)
            check(loc['is_jump'] == jump and delta < 1.e-6 and
                  abs(loc['face_m']-target) <= .5005*dx, loc)
            check(max(abs(c['Q']-sign*1.e-4) for c in y) < 1.e-14, 'steady flow')
            for i, c in enumerate(y):
                downstream = (i >= loc['face']) == (sign == 1)
                check((abs(c['Q']/c['A']) > c['c']) == (downstream != jump), 'wrong branch')
            if x == .12 and sign > 0:
                err.append(delta)
            print(name, n, sign, 'target, root, face [m]', target, loc['root_m'], loc['face_m'])
        if jump:
            check(err[2] < .09*err[0], 'jump location did not converge')
            run(name, base.replace('mu: 0.001', 'mu: 0'), error='automatic jump needs friction')
            run(name, base.replace('709.6270026722553', '1300'), error='isolated admissible root')
        else:
            run(name, base.replace('-25000', '0'), error='isolated admissible root')
            # A physical throat in the reference area, with just the linear
            # pressure gradient needed for sonic friction compatibility.
            text = base.split('pressurePolynomial')[0]+'pressurePolynomial: [1000, -251.32741228718345, 0]}\n    shockRegions:\n'
            for i in range(100):
                area = .0001*(1+20*((i+.5)*.002-.1)**2)
                text += f'      - {{from: {i}, A0: {area}, beta: 2000}}\n'
            loc, _ = simulate(name, text, audit)
            check(abs(loc['root_m']-.1) < 1.e-6, 'geometric throat')
            print('geometric throat [m]', loc['root_m'])
            text = base.split('pressurePolynomial')[0].rstrip(', ')+'}\n    shockRegions:\n'
            for i in range(100):
                p = 1000-100*math.cos(4*math.pi*(i+.5)/100)
                text += f'      - {{from: {i}, A0: 0.0001, Pext: {p}, beta: 2000}}\n'
            run(name, text, error='isolated admissible root')


def geometry():
    base = fixture('geometry')
    for exp, angle in ((2, 5), (3, 30), (2, 0)):
        text = base.replace('splitExponent: 2', f'splitExponent: {exp}').replace(
            'branchAngleDeg: 5', f'branchAngleDeg: {angle}')
        if angle != 5:
            # Vary the velocity ratios on a subcritical pulse.
            text = text.replace('ratio: 4, u: 1.8708286933869707', 'ratio: 1.12, u: 0.12')
            text = text.replace('axis: [1, 0, 0]', 'axis: [0, 2, 0]').replace(
                '[0.992546151641322, -0.121869343405147, 0]', '[0, 0.992546151641322, 0.121869343405147]')
            text = text.replace('Period: 0.04', 'Period: 0.065')
        s, a, _, nodes, _ = run('geometry', text)
        check(len(nodes) == 6*s['steps'] and a['node_loss_J'] > 0, 'missing geometry wave')
        if angle == 5:
            check(a['causal_splits'] > 0, 'missing shock split')
        weights = [r**(.5*exp) for r in (.6, .4)]
        for i in range(0, len(nodes), 3):
            parent, *legs = nodes[i:i+3]
            check(abs(sum(z['q'] for z in legs)+parent['q']) < 1.e-12, 'node discharge')
            for z, r, deg, w in zip(legs, (.6, .4), (angle, 7), weights):
                f = w/sum(weights)
                k = 1+(r/f)**2-2*r/f*math.cos(math.radians(deg))
                check(abs(z['angle_deg']-deg) < 1.e-10 and abs(z['K']-k) < 1.e-12, 'coefficient')
                check(abs(z['design_fraction']-f) < 1.e-12 and z['loss_power'] >= 0, 'passivity')
                q = z['q']
                check(abs(z['dp']-500*k*q*abs(q)/z['Aref']**2) < 1.e-7, 'loss convention')
                if z['split']:
                    check(abs(q+f*parent['q']) < 1.e-12, 'design split')
        print('geometry', exp, angle, [z['K'] for z in legs], 'loss [J]', a['node_loss_J'])
    run('geometry', base.replace('branchAngleDeg: 5', 'branchAngleDeg: -2'), error='invalid branchAngleDeg')
    run('geometry', base.replace('branchAngleDeg: 5', 'loss_proximal: 0.1'), error='conflicts')
    run('geometry', base.replace('[1, 0, 0]', '[0, 0, 0]'), error='invalid junction axis')


def circulation():
    names = 'LV SA SV RA RV PA PV LA'.split()
    gamma = 1-1/math.sqrt(2)

    def audit(root, s, cells):
        tree = root.name.endswith('tree')
        resistances = [22.5e6, 18.e6] if tree else [1.e7]
        v = [130.e-6, 300.e-6, 1650.e-6, 80.e-6, 130.e-6, 260.e-6, 420.e-6, 110.e-6]
        fits = [(10, 8, 200), (100, 50, 50), (1000, 1, 1), (10, 6, 11),
                (10, 4, 40), (100, 10, 10), (200, 6, 6), (10, 12, 18)]
        initial = sum(v) + s['volume0']
        data = list(rows(root, 'shock_loop'))
        check(len(data) == 2*s['steps'], 'trial committed twice')
        max_balance = max_mismatch = mass = t = 0.
        inertia = 28.e-6
        for a, b in zip(data[::2], data[1::2]):
            dt = a['dt']
            rates, slopes = [], []
            for j, r in enumerate((a, b)):
                ts = t+dt*(gamma if j == 0 else 1-gamma)
                check(r['stage'] == j and abs(r['stage_time']-ts) < 1.e-12, 'SDIRK abscissa')
                check(r['residual_m3'] < 2.1e-17 and r['closure_Pa'] < 2.e-8, 'Newton residual')
                p = [r['P_'+key] for key in names]
                q = [r[f'link_{k}'] for k in range(7)]
                # Independent directed flow graph and inertial pressure balance.
                rate = [0.]*8
                for k, resistance in enumerate([110.e6, 2.e6, 1.e6, 1.5e6, 10.e6, 1.e6, 1.e6]):
                    i, dest = k+1, (k+2) % 8
                    dp = p[i]-p[dest]
                    if k == 4:
                        slopes.append((dp-resistance*q[k])/1.e5)
                        actual = inertia+gamma*dt*slopes[-1]+(dt*(1-2*gamma)*slopes[0] if j else 0.)
                        check(abs(actual-q[k]) < 1.e-15, 'inertance')
                    else:
                        want = max(dp, 0.) if k in (2, 3, 6) else dp
                        check(abs(want-q[k]*resistance) < 1.e-8, 'valve or resistor')
                    rate[i] -= q[k]
                    rate[dest] += q[k]
                rate[0] += r['port_0']
                check(abs(min(0., r['wall_0']-p[0])-2.e6*r['port_0']) < 2.e-8, 'aortic valve')
                for k, z in enumerate(resistances, 1):
                    rate[1] += r[f'port_{k}']
                    check(abs(r[f'wall_{k}']-p[1]-z*r[f'port_{k}']) < 2.e-8, 'distal closure')
                rates.append(rate)
                for i, (v0, emin, emax) in enumerate(fits):
                    phase, dur = (.80, .18) if i in (3, 7) else (.86 if tree else .03, .4)
                    x = ((ts/.8-phase) % 1)/dur
                    e = 1.e6*(emin+(emax-emin)*math.sin(math.pi*min(x, 1))**2)
                    stage_v = v[i]+dt*(gamma*rate[i]+((1-2*gamma)*rates[0][i] if j else 0.))
                    max_mismatch = max(max_mismatch, abs(p[i]-e*(stage_v-v0*1.e-6)))
            t += dt
            inertia += .5*dt*sum(slopes)
            for i, key in enumerate(names):
                pred = v[i]+.5*dt*(rates[0][i]+rates[1][i])
                v[i] = b['V_'+key]
                max_balance = max(max_balance, abs(pred-v[i]))
            check(min(v) > 0 and abs(sum(v)-b['V0D']) < 1.e-15, 'volume')
            mass = max(mass, abs(sum(v)+b['V1D']-initial))
        check(max_balance < 1.e-16 and mass < 1.e-14 and max_mismatch < 1.e-7, 'closed circulation')
        check(abs(sum(r['A']*.006 for r in cells)-data[-1]['V1D']) < 1.e-15, '1D volume')
        check(abs(s['outward_volume']+s['volume']-s['volume0']) < 1.e-14, 'port quadrature')
        check(abs(t-(.8 if tree else 1.6)) < 1.e-12, 'cycle length')
        if tree:
            meta, = rows(root, 'cell_summary')
            check(meta['checks'] == len(cells)*s['steps'] and s['retries'] > 0, 'missing retry audit')
        peaks = []
        for k in ('port_0', 'link_2', 'link_3', 'link_6'):
            vals = [(-1 if k == 'port_0' else 1)*z[k] for z in data]
            check(min(vals) >= -1.e-14 and min(vals) < 1.e-12 and max(vals) > 1.e-5, 'valve cycle')
            peaks.append(max(vals))
        print(root.name, 'steps/retries', int(s['steps']), int(s['retries']), 'max total, chamber [m3],',
              'pressure residual [Pa]', mass, max_balance, max_mismatch, 'valve peaks [m3/s]', peaks)

    simulate('closed-heart', audit=audit)
    simulate('closed-tree', audit=audit)
    name = 'closed-heart'
    base = fixture(name)
    run(name, base.replace('SA, to: SV', 'missing, to: SV'), error='unknown circulation')
    run(name, base.replace('outletType: circulation', 'outletType: wall'), error='all terminals')
    run(name, base.replace('L: 100000', 'L: 100000, valve: true'), error='invalid circulation link')
    run(name, base.replace('  links:', '    - {name: isolated, V0: 0, volume: 1, E: 1}\n  links:'),
        error='disconnected circulation')
    run(name, base.replace('Ccfl:', 'shockTime: ader3, Ccfl:'), error='circulation requires')

    def state(root, s, cells):
        final = list(rows(root, 'shock_loop'))[-1]
        return [[final['V_'+k] for k in names], [c['A'] for c in cells], [c['Q'] for c in cells]]

    for phase in (.03, .86):
        runs = []
        for n in (16, 32, 64, 128, 1024):
            text = base.replace('Period: 0.8, cycles: 2', f'Period: 0.008, cycles: 1, nsteps: {n}')
            text = text.replace('M: 20', 'M: 8').replace('0.03, duration', f'{phase}, duration')
            text = text.replace('godunov_piecewise', 'godunov_piecewise, shockSpace: constant')
            runs.append(simulate(name, text, state))
        for i, field in enumerate(('V', 'A', 'Q')):
            errors = [sum(abs(u-v) for u, v in zip(r[i], runs[-1][i])) for r in runs[:-1]]
            orders = [math.log2(a/b) for a, b in zip(errors, errors[1:])]
            print('loop order', phase, field, errors, orders)
            check(min(orders) > 1.85, 'closed-loop order')


if __name__ == '__main__':
    entropy()
    locations()
    geometry()
    circulation()
