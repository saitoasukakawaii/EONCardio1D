"""Independent CLI checks of smooth entropy fluxes, front motion, CFD fit and implicit loops."""
import math
from pathlib import Path
import sys
from statistics import mean

from shock_cli import smooth
from shock_local import check, fixture, ledger, rows, run, simulate, taper

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'validation/shock/cfd'))
import calibrate


def convergence():
    base = smooth('hybrid_weno5', cell='cell_entropy_patch')
    errors = smooth('hybrid_weno5', cell='cell_entropy_smooth')
    check(math.log2(errors[-2]/errors[-1]) > 3 and errors[-1] < .1*base[-1], 'smooth order')
    check(taper('cell_entropy_smooth')[-1] > 1.95, 'taper self convergence')

    def audit(root, s, cells):
        defect = power = 0.
        prev = None
        for r in rows(root, 'cell_entropy'):
            if r['j'] == 0:
                check(r['correctionL_W'] == 0, 'inlet')
            else:
                check(prev == (r['Gleft'], r['correctionL_W']), 'non-shared power')
            if r['j']+1 == len(cells):
                check(r['correctionR_W'] == 0, 'outlet')
            prev = r['Gright'], r['correctionR_W']
            power = max(power, abs(prev[1]))
            a0 = math.pi*.01**2
            z = r['A']/a0
            eta = 500*r['Q']**2/r['A']+2000*a0*(2*(z**1.5-1)/3-(z-1))
            check(abs(eta-r['eta1']) < 1.e-14 and r['A'] > 0., 'smooth entropy')
            defect = max(defect, r['dx']*(r['eta1']-r['eta0'])+r['dt']*(r['Gright']-r['Gleft']))
        print('smooth max defect [J], correction [W]', defect, power)
        check(defect < 1.e-14 and power > 0, 'smooth flux correction')
    simulate('smooth-ader', audit=audit)
    for name in ('cell-network', 'J3-patch'):
        text = fixture(name).replace('cell_entropy_patch', 'cell_entropy').replace(
            'cell_entropy', 'cell_entropy_smooth')
        y = simulate(name, text, ledger)
        if name == 'J3-patch':
            z = [(r['A']-.000099)/(.00018074580009349496-.000099) for r in y if .01 < r['x'] < .03]
            check(max(max(z)-1, -min(z)) < 1.1e-5, 'J3 overshoot')


def tracking():
    def audit(root, s, cells):
        trace = list(rows(root, 'shock_tracks'))
        path = list(rows(root, 'shock_path'))
        check(len(trace) == 1+s['steps'] and all(x['active'] for x in trace), 'front lost')
        check(len(path) == 601 and all(abs(x['time']-i*.00005) < 1.e-15
                                       for i, x in enumerate(path)), 'sample times')
        check(all(x['continuous'] and x['momentum_error'] < .1 for x in trace[1:]), 'RH mismatch')
        return trace, [r['x_m'] for r in path]

    speed = 4*math.sqrt(3.5)/3
    for sign in (1, -1):
        for n in (120, 240, 480):
            x = .06 if sign == 1 else .18
            text = fixture('traveling').replace('M: 240', f'M: {n}').replace('x0: 0.06', f'x0: {x}')
            if sign == -1:
                text = text.replace('ratio: 1}', 'ratio: 4, u: -1.8708286933869707}').replace(
                    'ratio: 4, u: 1.8708286933869707', 'ratio: 1')
            text = text.replace('from: 60', f'from: {round(n*x/.24)}')
            trace, path = simulate('traveling', text, audit)
            err = max(abs(y-x-sign*speed*i*.00005) for i, y in enumerate(path))
            print('traveling', sign, n, 'max error [m], cells', err, err*n/.24)
            check(err < .04*.24/n and all(sign*(b-a) > 0 for a, b in zip(path, path[1:])), 'shock trajectory')
            check(abs(trace[-1]['s_RH']-sign*speed) < .03, 'shock speed')
    paths = []
    for n in (120, 240, 480):
        text = fixture('traveling').replace('mu: 0}', 'mu: 0.035}').replace('M: 240', f'M: {n}')
        text = text.replace('from: 60', f'from: {n//4}')
        trace, path = simulate('traveling', text, audit)
        paths.append(path)
    err = [max(abs(a-b) for a, b in zip(coarse, fine)) for coarse, fine in zip(paths, paths[1:])]
    print('viscous path differences [m], initial and final RH speed', err, speed, trace[-1]['s_RH'])
    check(err[1] < err[0] and trace[-1]['s_RH'] < speed-.01, 'viscous trajectory')

    def absent(root, s, cells):
        check(not any(x['active'] for x in rows(root, 'shock_tracks')), 'spurious detection')
        check(not list(rows(root, 'shock_path')), 'extrapolated lost front')
    simulate('traveling', fixture('traveling').replace('ratio: 4, u: 1.8708286933869707', 'ratio: 1'), absent)


def calibration():
    data = list(calibrate.extract(calibrate.HERE/'sections.csv'))
    beta = calibrate.report(data)
    held = [x for x in data if x['group'] == 'test']
    check(len(held) == 12 and len(data) == 40 and mean(x['rel_error'] for x in held) < .06, 'CFD holdout')
    check(not {x['angle'] for x in held} & {x['angle'] for x in data if x['group'] == 'train'}, 'leak')
    _, _, _, logs, _ = run('calibrated')
    c = math.cos(math.radians(70))
    eps2 = 1.e-8
    check(len(logs) > 0, 'no junctions')
    for i in range(0, len(logs), 3):
        p, a, b = logs[i:i+3]
        up, u = -p['q']/p['Aref'], a['q']/a['Aref']
        check(abs(a['q']-b['q']) < 1.e-14 and abs(a['q']+b['q']+p['q']) < 1.e-14, 'split')
        re = 1000*.0032*math.sqrt(u*u+eps2)/.004
        check(abs(re-a['Re_eff']) < 1.e-10 and a['in_Re_range'], 'calibration range')
        ref = (u*u+up*up-2*u*up*c+eps2*(1+1.28**2-2*1.28*c))/(u*u+eps2)
        K = ref+(beta[0]+beta[1]*c+beta[2]*.05)/re
        check(abs(K-a['K']) < 1.e-7 and abs(K-b['K']) < 1.e-7 and 3 < re < 14, 'K trace')
        check(abs(a['dp']-500*K*u*abs(u)) < 1.e-7 and a['loss_power'] >= 0, 'power')
    run('calibrated', fixture('calibrated').replace('AngleDeg: 70', 'AngleDeg: 15'), 'geometry range')
    print('last calibrated K, Re', K, re)


def balance(root, s, cells):
    history = list(rows(root, 'shock_implicit'))
    loop = list(rows(root, 'shock_loop'))
    check(s['steps'] == len(history) == len(loop), 'published trial or missing stage')
    check(max(h['residual'] for h in history) <= 2.e-12, 'midpoint convergence')
    check(max(abs(h['total_error']) for h in loop) < 1.e-14, 'closed volume')
    check(max(h['closure_Pa'] for h in loop) < 1.e-5, 'port pressure')
    check(all(abs(r['time']-r['dt']/2-r['stage_time']) < 1.e-14 for r in loop), 'stage time')
    return history, loop


def tree(root, s, cells):
    history, loop = balance(root, s, cells)
    peak = max(h['courant'] for h in history)
    check(peak > 2 and len(loop) == 12, 'large step test')
    names = 'LV SA SV RA RV PA PV LA'.split()
    volumes = [v*1.e-6 for v in (130, 300, 1650, 80, 130, 260, 420, 110)]
    inertia = .000028
    state = {}
    records = list(rows(root, 'shock_implicit_cells'))
    nodes = list(rows(root, 'shock_nodes'))
    check(len(records) == len(loop)*44 and len(nodes) == len(loop)*3, 'missing ledger')
    for j, r in enumerate(loop):
        dt = r['dt']
        q = [r[f'link_{k}'] for k in range(7)]
        a, b, c = [r[f'port_{k}'] for k in range(3)]
        rates = [q[6]+a, b+c-q[0], *(u-v for u, v in zip(q, q[1:]))]
        for i, name in enumerate(names):
            end = r['V_'+name]
            check(abs(end-volumes[i]-dt*rates[i]) < 1.e-16 and end > 0, 'chamber volume')
            if name == 'LV':
                phase = (r['stage_time']/.8-.86) % 1
                e = 8.e6+192.e6*math.sin(math.pi*phase/.4)**2
                check(abs(r['P_LV']-e*((end+volumes[i])/2-.00001)) < 1.e-5, 'LV elastance')
            volumes[i] = end
        end_flow = inertia+dt*(r['P_PA']-r['P_PV']-1.e7*q[4])/1.e5
        check(abs((end_flow+inertia)/2-q[4]) < 1.e-15, 'inductance')
        inertia = end_flow
        block = records[j*44:(j+1)*44]
        check(abs(block[0]['left_A']+a) < 1.e-17 and abs(block[31]['right_A']-b) < 1.e-17
              and abs(block[-1]['right_A']-c) < 1.e-17, 'port flux mismatch')
        for face, flux in zip(nodes[j*3:j*3+3], (-block[19]['right_A'], block[20]['left_A'], block[32]['left_A'])):
            check(face['weight'] == dt and abs(face['q']-flux) < 1.e-17, 'junction coupling')
        for z in block:
            key = z['vessel'], z['j']
            if key in state:
                check(state[key] == (z['A0'], z['Q0']), 'rollback')
            state[key] = z['A'], z['Q']
            source = -22*math.pi*.004/1060*z['Q_mid']/z['A_mid']
            check(abs(source-z['source_Q']) < 1.e-14, 'momentum source')
            for k in ('A', 'Q'):
                change = dt*((z['left_'+k]-z['right_'+k])/z['dx']+(source if k == 'Q' else 0))
                check(abs(z[k]-z[k+'0']-change) < 1.e-16, 'FV residual')
                check(abs(z[k+'_mid']-.5*(z[k]+z[k+'0'])) < 1.e-14, 'not fully implicit')
    check(all(state[z['vessel'], z['j']] == (z['A'], z['Q']) for z in cells), 'wrong final state')
    print('implicit tree peak Courant, max residual, drift [m3]', peak,
          max(h['residual'] for h in history), max(abs(h['total_error']) for h in loop))


def temporal():
    base = fixture('closed-heart').replace('M: 20', 'M: 8').replace('phase: 0.03', 'phase: 0.86')
    base = base.replace('Period: 0.8, cycles: 2', 'Period: 0.008, cycles: 1, shockTime: implicit_midpoint')

    def state(root, s, cells):
        history, loop = balance(root, s, cells)
        return [[c['A'] for c in cells], [c['Q'] for c in cells],
                [v for k, v in loop[-1].items() if k.startswith('V_')]]

    samples = [simulate('closed-heart', base.replace('cycles: 1', f'cycles: 1, nsteps: {n}'), state)
               for n in (8, 16, 32, 64, 128, 1024)]
    for i, key in enumerate(('A', 'Q', 'V')):
        err = [sum(abs(a-b) for a, b in zip(z[i], samples[-1][i])) for z in samples[:-1]]
        orders = [math.log2(a/b) for a, b in zip(err, err[1:])]
        print('temporal', key, err, orders)
        check(1.92 < orders[-1] < 2.10, 'midpoint convergence')


def cycle(root, s, cells):
    history, loop = balance(root, s, cells)
    events = list(rows(root, 'shock_events'))
    keys = {(e['is_port'], e['index'], e['opens']) for e in events}
    check(len(events) == 8 and keys == {(p, k, d) for p, k in ((0, 2), (0, 3), (0, 6), (1, 0))
                                        for d in (0, 1)}, 'cycle valve transitions')
    grid = {r['macro']: r['time'] for r in history}
    check(len(grid) == 400 and all(abs(t-.002*i) < 1.e-14 for i, t in grid.items()), 'macro schedule')
    print('closed cycle substeps, switches, peak Courant, drift [m3]', len(history), len(events),
          max(r['courant'] for r in history), max(abs(r['total_error']) for r in loop))


def switches():
    def audit(root, s, cells):
        history, loop = balance(root, s, cells)
        events = list(rows(root, 'shock_events'))
        seq = [(e['is_port'], e['index'], e['opens']) for e in events]
        check(seq == [(0, 6, 0), (0, 3, 1), (1, 0, 1), (1, 0, 0), (0, 3, 0), (0, 6, 1)], seq)
        end = {h['time'] for h in history}
        for e in events:
            check(e['t_right'] in end and e['t_left'] <= e['t_root'] <= e['t_right']
                  and 0 < e['t_right']-e['t_left'] <= 1.00001e-7, 'event bracket')
            check((e['gap_left_Pa'] > 0) != (e['gap_right_Pa'] > 0), 'false event')
        check(abs(loop[-1]['time']-.012) < 1.e-15 and
              abs(math.fsum(h['dt'] for h in history)-loop[-1]['time']) < 1.e-15, 'lost time')
        return [e['t_root'] for e in events], history

    coarse, h = simulate('multi-switch', audit=audit)
    check(all(r['macro'] == 1 for r in h), 'expected one nominal step')
    fine, _ = simulate('multi-switch', fixture('multi-switch').replace('nsteps: 1', 'nsteps: 512'), audit)
    error = max(abs(a-b) for a, b in zip(coarse, fine))
    print('six switches, one macro step', coarse, 'substeps', len(h), 'max deviation vs 512 steps [s]', error)
    check(error < .00002, 'event drift')
    run('multi-switch', fixture('multi-switch').replace('eventSamples: 16', 'eventSamples: 0'), 'eventSamples')


if __name__ == '__main__':
    convergence()
    tracking()
    calibration()
    simulate('implicit-tree', audit=tree)
    simulate('implicit-cycle', audit=cycle)
    temporal()
    switches()
