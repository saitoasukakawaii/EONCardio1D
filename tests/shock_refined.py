"""Independent checks of the refined solver options. Only the standard library is needed."""
import math

from shock_local import simulate, rows, fixture, check, run, ledger, taper, tail_pressure


def subcell_profile(x, n):
    # Independent RK4 in physical distance. Integrate A and its volume
    # simultaneously, without using the steady primitive of the solver.
    def root(f, lo, hi):
        for _ in range(75):
            mid = (hi+lo)/2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        return (hi+lo)/2

    def rhs(r):
        return -8*math.pi*.001/1000/.0001/(r**1.5-1/r)

    def integrate(r, h):
        k1 = rhs(r)
        r2 = r+h*k1/2
        k2 = rhs(r2)
        r3 = r+h*k2/2
        k3 = rhs(r3)
        r4 = r+h*k3
        return r+h*(k1+2*k2+2*k3+rhs(r4))/6, h*(r+2*r2+2*r3+r4)/6

    r = root(lambda a: 1000-2000*(math.sqrt(a)-1)-500/a**2, .1, 1)
    dx, result = .2/n, []
    k = min(int(x/dx+1.e-10), n-1)
    for i in range(n):
        if i == k:
            r, before = integrate(r, x-i*dx)
            flux = 1/r+2*r**1.5/3
            r = root(lambda a: 1/a+2*a**1.5/3-flux, 1, 5)
            r, after = integrate(r, (i+1)*dx-x)
            integral = before+after
        else:
            r, integral = integrate(r, dx)
        result.append(.0001*integral/dx)
    return result


def stationary():
    name = 'jump-subcell'
    base = fixture(name)
    for n, x in ((50, .143), (100, .143), (200, .143), (100, .12), (100, .0972)):
        ref = subcell_profile(x, n)
        dx = .2/n
        for sign in (1, -1):
            text = base.replace('M: 100', f'M: {n}').replace('Q: 0.0001', f'Q: {sign*.0001}')
            text = text.replace('705.8815851721206', str(tail_pressure(x)))
            def audit(root, s, y):
                z, = rows(root, 'shock_subcell')
                return s, z, y
            s, z, cells = simulate(name, text, audit)
            loc = z['x_m'] if sign > 0 else .2-z['x_m']
            err = max(abs(a-c['A']) for a, c in zip(ref, cells[::sign]))
            check(abs(loc-x) < 1.e-10 and err < 1.e-12, (z, err))
            check(s['retries'] == 0 and max(abs(c['Q']-sign*1.e-4) for c in cells) < 1.e-14, 'balance')
            check(0 <= z['fast_fraction'] <= 1 and abs(z['head_residual_Pa']) < 1.e-8, z)
            j = int(z['j'])
            weight = z['fast_fraction'] if sign > 0 else 1-z['fast_fraction']
            check(abs((j+weight)*dx-z['x_m']) < 1.e-14 and cells[j]['A'] == z['A_mean'], z)
            a, b = z['A_fast']/.0001, z['A_slow']/.0001
            check(a < 1 < b and abs(1/a-1/b+2*(a**1.5-b**1.5)/3) < 1.e-10, 'jump momentum')
            print('subcell', n, sign, x, 'root error [m], max mean area error [m2]', abs(loc-x), err)
    run(name, base.replace('mu: 0.001', 'mu: 0'), error='subcell jump needs')
    run(name, base.replace('705.8815851721206', '1300'), error='no admissible subcell')
    # Ensure perturbations still propagate through a balanced reference.
    _, cells = simulate(name, base.replace('outletType: transmissive', 'outletType: P\n    outletValue: 515'))
    check(max(abs(c['Q']-.0001) for c in cells) > 1.e-7, 'frozen solution')


def dynamic(root, s, cells):
    records = list(rows(root, 'shock_nodes'))
    check(len(records) == 6*s['steps'], 'uncommitted stage in junction history')
    coefficients = [[], []]
    residual = loss = 0.
    for k in range(0, len(records), 3):
        p, *legs = records[k:k+3]
        up = -p['q']/p['Aref']
        check(abs(p['q']+sum(x['q'] for x in legs)) < 1.e-12, 'mass at branch')
        for j, z in enumerate(legs):
            r = (.6, .4)[j] if root.name == 'results-flow-split' else ((8/12)**2, (9/12)**2)[j]
            ratio = r/z['design_fraction']
            c = math.cos(math.radians(z['angle_deg']))
            design = 1+ratio**2-2*ratio*c
            u = z['q']/z['Aref']
            want = (u*u+up*up-2*u*up*c+.01*design)/(u*u+.01)
            residual = max(residual, abs(want-z['K'])/(1+want))
            rho = 1000 if root.name == 'results-flow-split' else 1060
            check(z['K'] >= 0 and z['loss_power'] >= 0 and
                  abs(z['dp']-.5*rho*z['K']*u*abs(u)) < 1.e-7, 'pressure drop')
            loss += z['weight']*z['loss_power']
            coefficients[j].append(z['K'])
    advanced, = rows(root, 'shock_advanced')
    check(residual < 1.1e-10 and abs(loss-advanced['node_loss_J']) < 1.e-13 and loss > 0., 'loss closure')
    if root.name == 'results-flow-split':
        check(advanced['causal_splits'] > 0., 'no transmitted wave')
    else:
        check(any(z['q'] < -1.e-7 and z['vessel'] != 1 for z in records), 'missing reverse flow')
        events(root, s, cells)
    span = [(min(a), max(a)) for a in coefficients]
    check(all(b-a > 1.e-5 for a,b in span), 'unchanged K')
    print(root.name, 'K ranges, residual, work [J]', span, residual, loss)
    return loss


def events(root, s, cells):
    data = list(rows(root, 'shock_loop'))
    switches = list(rows(root, 'shock_events'))
    check(len(data) == 2*s['steps'], 'rejected step published')
    t = 0.
    mass = s['volume0'] + .00308
    drift = 0.
    for a, b in zip(data[::2], data[1::2]):
        t += b['dt']
        check(abs(b['time']-t) < 1.e-12 and a['time'] == b['time'], 'event timeline')
        drift = max(drift, abs(sum(v for k,v in b.items() if k.startswith('V_'))+b['V1D']-mass))
        check(min(v for k,v in b.items() if k.startswith('V_')) > 0., 'negative volume')
    check(drift < 1.e-14 and abs(t-s['time']) < 1.e-12, 'event rollback')
    previous = {}
    for e in switches:
        key = e['is_port'], e['index']
        check(e['t_left'] <= e['t_root'] <= e['t_right'] and e['t_right']-e['t_left'] <= 2.00001e-6,
              'event bracket')
        check((e['gap_left_Pa'] > 0) != (e['gap_right_Pa'] > 0) and
              e['opens'] == (e['gap_right_Pa'] > 0), 'event direction')
        check(key not in previous or previous[key] != e['opens'], 'duplicate event')
        previous[key] = e['opens']
    check(len(previous) == 4, 'expected three 0D valves and one 1D port')
    print(root.name, 'steps, retries, events, max drift [m3]', int(s['steps']), int(s['retries']),
          len(switches), drift)
    return switches


def switching_order():
    name = 'valve-events'
    base = fixture(name).replace('M: 20', 'M: 8').replace(
        'godunov_piecewise', 'godunov_piecewise, shockSpace: constant')

    def state(root, s, cells):
        data = list(rows(root, 'shock_loop'))
        ev = list(rows(root, 'shock_events'))
        check(len(data) == 2*s['steps'] and s['time'] == .104, 'fixed schedule')
        check([(e['is_port'], e['index'], e['opens']) for e in ev] ==
              [(0, 6, 0), (0, 3, 1), (1, 0, 1)], 'wrong switching sequence')
        check(all(0 < e['t_right']-e['t_left'] < 2.00001e-6 for e in ev), 'event width')
        # Original output times must survive subdivision of a nominal step.
        times = {round(r['time'], 13) for r in data}
        check(all(round(.104*j/n, 13) in times for j in range(1,n+1)), 'lost time point')
        return [[e['t_root'] for e in ev], [v for k,v in data[-1].items() if k.startswith('V_')],
                [c['A'] for c in cells], [c['Q'] for c in cells]]

    series = []
    for n in (128, 256, 512, 1024, 4096):
        text = base.replace('Period: 0.8, cycles: 2', f'Period: 0.104, cycles: 1, nsteps: {n}')
        series.append(simulate(name, text, state))
    print('valve reference [s]', series[-1][0])
    for i, key in enumerate(('switch', 'V', 'A', 'Q')):
        errors = [sum(abs(a-b) for a,b in zip(test[i], series[-1][i])) for test in series[:-1]]
        order = [math.log2(a/b) for a,b in zip(errors, errors[1:])]
        check(min(order) > 1.85, (key, order))
        print('crossing order', key, errors, order)
    run(name, base.replace('eventTolerance: 0.000002', 'eventTolerance: 0'), error='eventTolerance')


def throat():
    name = 'sonic-subcell'
    base = fixture(name)

    def audit(root, s, y):
        z, = rows(root, 'shock_subcell')
        check(s['retries'] == 0 and z['is_jump'] == 0 and 0 <= z['fast_fraction'] <= 1, z)
        check(abs(z['A_fast']-.0001) < 1.e-16 and z['A_slow'] == z['A_fast'], 'critical area')
        return z, y

    previous = None
    for n in (50, 100, 200, 400):
        profiles = []
        for sign in (1, -1):
            x = .103 if sign > 0 else .097
            text = base.replace('M: 100', f'M: {n}').replace('Q: 0.0001', f'Q: {sign*.0001}')
            text = text.replace('4898.672587712817', str(50000*x-sign*80*math.pi))
            z, y = simulate(name, text, audit)
            check(abs(z['x_m']-x) < 1.e-13 and max(abs(c['Q']-sign*.0001) for c in y) < 1.e-14, z)
            check(abs(z['A_mean']-y[int(z['j'])]['A']) < 1.e-16, 'wrong cut average')
            profile = [c['A'] for c in y[::sign]]
            check(profile[0] > .0001 > profile[-1] and all(l > r for l,r in zip(profile,profile[1:])),
                  'expected subcritical then supercritical')
            profiles.append(profile)
        check(max(abs(a-b) for a,b in zip(*profiles)) < 1.e-15, 'reversed throat')
        if previous:
            error = max(abs(a-.5*(l+r)) for a,l,r in zip(previous, profile[::2], profile[1::2]))
            check(error < 1.e-9, 'control volume refinement')
            print('throat', n, 'max mean area difference [m2]', error)
        previous = profile
    run(name, base.replace('-25000', '25000'), error='concave quadratic')
    run(name, base.replace('4898.672587712817', '20000'), error='outside vessel')


def patch():
    star, a0 = .00018074580009349496, .000099
    base = fixture('J3-patch')
    for n in (100, 200, 400):
        cfg = base.replace('M: 300', f'M: {3*n//2}').replace('from: 60', f'from: {3*n//10}')
        direct = cfg.replace('ratio: 0.9', 'A: 0.000099').replace('ratio: 1.6', 'A: 0.000208')
        for key, text in (('ratio', cfg), ('direct', direct)):
            if key == 'ratio' and n == 200:
                y = simulate('J3-patch', text, ledger)
            else:
                _, y = simulate('J3-patch', text.replace('cellLedger: true', 'cellLedger: false'))
            values = [(c['A']-a0)/(star-a0) for c in y if abs(c['x']-.0203656) < 2/n]
            over = max(0, max(values)-1, -min(values))
            print('patch J3 overshoot', n, key, over)
            check(over < 1.1e-5, 'J3 overshoot')
    simulate('cell-network', fixture('cell-network').replace('cell_entropy', 'cell_entropy_patch'), ledger)
    taper('cell_entropy_patch')
    s, y = simulate('J2-reservoir')
    check(s['low_order_steps'] == 0 and max(abs(z['Q']) for z in y) > .0001, 'reservoir')
    print('J2 reservoir retries, downgrades', int(s['retries']), int(s['low_order_steps']))


if __name__ == '__main__':
    stationary()
    throat()
    simulate('flow-split', audit=dynamic)
    run('flow-split', fixture('flow-split').replace('lossVelocity: 0.1', 'lossVelocity: -1'),
        error='positive lossVelocity')
    simulate('valve-events', audit=events)
    simulate('flow-tree', audit=dynamic)
    switching_order()
    patch()
