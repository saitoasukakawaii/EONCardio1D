"""CLI verification of unsplit drag, fitted shocks and high-order closed ports."""
import csv
import math
import re
import sys
from shock_extended import (area, audit_entropy, balance, check, cycle, fixture,
                            lineage, network, orders, rows, run, self_errors, simulate)

# Only the integrated A and Q samples depend on platform libm. The same
# sin(x)**6 pulse differed by up to 5.62e-16 relative on Linux. Allow eight
# binary64 epsilons for the power and weighted sum, with no absolute floor.
# Also enforce the upstream per-field limits of 8 ulps for A and 16 for Q.
_number = r'-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?'
_region = re.compile(rf'      - \{{from: ([0-9]+), A: ({_number}), Q: ({_number})\}}')


def check_waveform_fixture(expected, actual):
    rows_ref, rows_run = expected.splitlines(), actual.splitlines()
    check(len(rows_ref) == len(rows_run), 'waveform line count')
    for i, (left, right) in enumerate(zip(rows_ref, rows_run), 1):
        a, b = _region.fullmatch(left), _region.fullmatch(right)
        if not a or not b:
            check(left == right, f'input line {i}: {left} != {right}')
            continue
        check(a[1] == b[1], f'input line {i}: cell index')
        for j, key, ulps in ((2, 'A', 8), (3, 'Q', 16)):
            x, y = float(a[j]), float(b[j])
            check(math.isfinite(x) and math.isfinite(y) and
                  abs(x-y) <= ulps*math.ulp(x) and
                  math.isclose(x, y, rel_tol=8*sys.float_info.epsilon, abs_tol=0.0),
                  f'input line {i}: {key} {x} != {y}')


def drag_case(n, scheme='cell_entropy_drag4', ledger=False):
    def pulse(x, a0):
        u = .005*math.sin(math.pi*x)**6
        a = a0*(1+u)**4
        return a-a0, 4*u*a
    return network(n, scheme, ledger, pulse).replace('mu: 0}', 'mu: 0.004}')


def field(y):
    return [[c['A']-area(int(c['vessel']), c['x']) for c in y], [c['Q'] for c in y]]


def drag():
    def audit(root, s, cells):
        audit_entropy(root, s, cells)
        h = list(rows(root, 'cell_entropy'))
        loss = math.fsum(r['drag_J'] for r in h)
        check(loss > 0 and min(r['drag_J'] for r in h) >= 0, 'friction work')
        initial = math.fsum(r['eta0']*r['dx'] for r in h[:len(cells)])
        final = math.fsum(r['eta1']*r['dx'] for r in h[-len(cells):])
        check(initial >= final+loss-1.e-14 and final > 0, 'net energy')
        print('initial, final and drag [J]', initial, final, loss)

    check_waveform_fixture(fixture('drag-tree').replace('results-drag-tree','results-smooth-tree'),
                           drag_case(50, ledger=True))
    simulate('drag-tree', audit=audit)
    for scheme in ('cell_entropy_rk4','cell_entropy_drag4'):
        fields = []
        for n in (100,200,400,800):
            s, _, y, log, _ = run('smooth-tree', drag_case(n,scheme))
            check(len(log)==s['steps']*12 and not s['retries'], 'unexpected fallback')
            check(all(max(abs(r['Q']) for r in y if r['vessel']==j)>1.e-8 for j in (1,2)), 'no transmission')
            fields.append(field(y))
        for key,f in zip(('dA','Q'),zip(*fields)):
            orders(scheme+' viscous '+key,self_errors(f),3.5 if scheme.endswith('drag4') else 1.6)
    old = fixture('J3-patch').replace('cell_entropy_patch','cell_entropy_smooth').replace(
        'shockTime: ssprk2, shockSpace: hybrid_weno5, ', '').replace('cellLedger: true','cellLedger: false')
    # This discontinuity must run the same fallback without double applying drag.
    old = old.replace('mu: 0}', 'mu: 0.004}')
    new = old.replace('cell_entropy_smooth','cell_entropy_drag4')
    check(simulate('J3-patch',old)[1]==simulate('J3-patch',new)[1], 'fallback mismatch')


def loop_case(n, space='fv4_port'):
    def pulse(x,a0):
        return a0*((1+.005*math.sin(math.pi*x)**8)**4-1), 0.
    text = network(n, 'godunov_piecewise', pulse=pulse)
    chambers = ['A','B','C','D','E','F','G','H']
    model = ['outputDir: results-port-tree','blood: {rho: 1000, mu: 0.0035}',
             f'solver: {{scheme: godunov_piecewise, shockTime: implicit_midpoint, shockSpace: {space}, '
             f'nsteps: {n*n//12}, Period: 1.58, cycles: 1}}',
             'circulation:', '  period: 1.58', '  chambers:']
    for i,c in enumerate(chambers):
        e = 12000000 if i==0 else 9000000
        model.append(f'    - {{name: {c}, volume: 0.00018, V0: 0.00018, E: {e}}}')
    model.append('  links:')
    for c,d in zip(chambers[1:],chambers[2:]+['A']):
        model.append(f'    - {{from: {c}, to: {d}, R: 1200000}}')
    text = '\n'.join(model)+'\n'+text[text.index('network:'):]
    text = text.replace('inlet: wall','inlet: circulation\n    proximalChamber: A\n    R_proximal: 1200000')
    text = text.replace('outletType: wall','outletType: circulation\n    distalChamber: B\n    R_distal: 4000000')
    return text.replace('    hR:', '    gamma_profile: 2\n    hR:')


def loop_fields(root,s,cells):
    h,y = balance(root,s,cells)
    block = len(y)//16
    check(block>0 and 16*block==len(y), 'time bins')
    # Integrate the same 16 physical windows on all grids, not unmatched midpoint samples.
    q = [math.fsum(r['dt']*r[f'port_{i}'] for r in y[a:a+block])
         for i in range(3) for a in range(0,len(y),block)]
    d = [y[-1]['V_'+k]-.00018 for k in 'ABCDEFGH']
    check(all(max(map(abs,q[i:i+16])) > 1.e-9 for i in range(0,48,16)), 'inactive port')
    check(min(map(abs,d))>1.e-12, 'inactive chamber')
    return [*field(cells),q,d]


def loops():
    check_waveform_fixture(fixture('port-tree'), loop_case(24))
    for space in ('fv4','fv4_port'):
        fields = [simulate('port-tree',loop_case(n,space),loop_fields,timeout=240) for n in (24,48,96,192)]
        for key,f in zip(('dA','Q','ports','volumes'),zip(*fields)):
            err = self_errors(f) if key in ('dA','Q') else [
                sum(abs(i-j) for i,j in zip(a,b))/sum(map(abs,a)) for a,b in zip(f,f[1:])]
            orders(space+' network '+key,err,3.4 if space=='fv4_port' else 2.)
    simulate('port-cycle',audit=cycle)


def fitted(root,s,cells):
    event, ends, _ = lineage(root,s,cells)
    def load(kind):
        with (root/('shock_'+kind+'.csv')).open() as f:
            return list(csv.DictReader(f))
    events = load('fitted_events')
    paths = load('fitted_paths')
    raw = load('segments')
    check([r['kind'] for r in events]==[e['kind'] for e in event if e['kind']!='birth'],'lost event')
    last = {}
    start = {}
    for r in paths:
        i = r['id']
        a,b = (r['t0'],r['x0']),(r['t1'],r['x1'])
        check(float(b[0])>float(a[0]) and last.get(i,a)==a,'fitted path continuity')
        start.setdefault(i,a)
        last[i] = b
    for e in events:
        a,b,c = e['parent'],e['other'],e['child']
        pt = e['time'],e['x_m']
        if e['kind']=='merge':
            check(last[a]==last[b]==start[c]==pt and int(e['samples'])>=7,'intersection')
        elif e['kind']=='transmit':
            check(last[a][0]==pt[0] and start[c]==pt, 'fitted crossing')
    return events,paths,raw,cells


def front_tests():
    def du(a,b):
        return math.sqrt(2*(a**1.5-b**1.5)*(a-b)/(3*a*b))
    fast,slow = 2*(du(4,2)+du(2,1))-du(2,1), 2*du(2,1)
    exact = .04/(fast-slow)
    for n in (240,480,960):
        text = fixture('merge').replace('M: 480',f'M: {n}').replace('from: 80,','from: MARK,')
        text = text.replace('from: 160,',f'from: {n//3},').replace('MARK',str(n//6))
        text = text.replace('minJump: 0.2','minJump: 0.2, refine: true')
        events,_,_,_ = simulate('merge',text,fitted)
        m, = events
        raw,fit = [abs(float(m[k])-exact) for k in ('raw_time','time')]
        dx = abs(float(m['x_m'])-(.08+slow*exact))
        print('merge N, raw/fitted error [s], position error [m]',n,raw,fit,dx)
        check(fit<.025*raw and dx<4.e-5, 'merge timing')

    # The parallel, area-matched split has an analytic transmitted speed.
    def cross(lines,leg,x):
        for r in lines:
            if int(r['vessel'])==leg and float(r['x0'])<=x<float(r['x1']):
                t = float(r['t0'])
                return t+(x-float(r['x0']))*(float(r['t1'])-t)/(float(r['x1'])-float(r['x0']))
        raise AssertionError('missing station')
    v = 4*math.sqrt(3.5)/3
    for n in (100,200,400):
        text = fixture('aligned-front').replace('M: 100',f'M: {n}').replace('from: 50,',f'from: {n//2},')
        ev,paths,raw,_ = simulate('aligned-front',text,fitted)
        arrival, = [e for e in ev if e['kind']=='arrival']
        t0,t1 = (abs(float(arrival[k])-.05/v) for k in ('raw_time','time'))
        dx = .1/n
        a,b = [max(abs(cross(lines,j,x)-(.05+x)/v) for j in (1,2)
                   for x in (2*dx,4*dx,6*dx)) for lines in (raw,paths)]
        print('transmission N, node raw/fit and station raw/fit errors [s]',n,t0,t1,a,b)
        check(t1<.2*t0 and b<.05*a and b<3.e-6,'transmitted arrival')
    ev,_,_,cells = simulate('fitted-front',audit=fitted)
    check([e['kind'] for e in ev]==['merge','arrival','transmit','transmit'],'split after merge')
    check(cells==simulate('merge-split')[1], 'tracking altered flow')


def switches():
    def audit(root,s,cells):
        history, _ = balance(root,s,cells)
        r = list(rows(root,'shock_events'))
        check([(e['is_port'],e['index'],e['opens']) for e in r]==
              [(0,6,0),(0,3,1),(1,0,1),(1,0,0),(0,3,0),(0,6,1)],'event order')
        check(all(0<e['t_right']-e['t_left']<=1.00001e-9 for e in r),'bracket')
        return [e['t_root'] for e in r],len(history)
    text = fixture('port-switch')
    ref,_ = simulate('port-switch',text.replace('nsteps: 1,','nsteps: 4096,').replace(
        'eventSubdivisions: 384',''),audit)
    t,steps = simulate('port-switch',audit=audit)
    err = max(abs(a-b) for a,b in zip(t,ref))
    print('cubic port, substeps, six switches vs 4096 [s]',steps,err)
    check(err<3.e-8,'pulse timing')


def calibration():
    import grid_study as g
    stats,data,extra,legs,b = g.evaluate(g.HERE/g.RAW)
    check(len(stats)==106 and len(data)==52 and len(extra)==2, 'three-grid sweep')
    check(max(r['Re'] for r in legs)>1000 and all(
        (r['geometry'] in g.base.HOLDOUT)==(r['group']=='test') for r in legs), 'fit groups')
    check(g.convergence(1,1.1,1.05)[2]=='' and g.convergence(1,2,4)[2]=='','irregular GCI')
    for r in data+extra:
        if r['status']=='pass':
            p = math.log(abs((r['coarse']-r['medium'])/(r['medium']-r['fine'])),1.4)
            index = 1.25*abs(r['medium']/r['fine']-1)/(1.4**min(p,2.)-1)
            check(p>0 and abs(r['GCI']-index)<1.e-10 and index<=.05,'GCI replay')
    check(sum(r['retained'] for r in data if r['drho']==.0016 and r['geometry'] in (1,9))==4,
          'representative paired convergence')
    check(all(r['grid']!='pass' for r in legs if r['geometry']==4 and r['drho']==.0016),
          'fourth grid overrules first triplet')
    for n in g.RADII:
        x,y = [stats[g.case(4,.0016,n,mode)[0]] for mode in ('curved','mirror')]
        check(max(abs(x[k]/y[k]-1) for k in ('Re','K1','K2','split1','split2'))<.001,'symmetry')
    for file,records in [('grid_runs',list(stats.values())),('grid_fit',legs),('grid_gci',data+extra)]:
        with (g.HERE/(file+'.csv')).open() as f:
            saved = list(csv.DictReader(f))
        check(len(saved)==len(records),file)
        for old,new in zip(saved,records):
            for key,value in new.items():
                check(old[key]==str(value) if isinstance(value,str) else
                      math.isclose(float(old[key]),value,rel_tol=1.e-8,abs_tol=1.e-12),file+' '+key)
    z = [r['previous']/r['K'] for r in legs if r['group']=='train' and r['grid']=='pass']
    scale = math.fsum(z)/math.fsum(x*x for x in z)
    for name,beta in [('grid-fit',b),('grid-pass',[scale*x for x in g.OLD])]:
        txt = fixture(name)
        bounds = [float(x) for x in txt.split('lossReRange: [')[1].split(']')[0].split(',')]
        _,_,_,log,_ = run(name)
        check(log and len(log)%3==0,'missing loss stages')
        errors = []
        for i in range(0,len(log),3):
            p,*out = log[i:i+3]
            up = -p['q']/p['Aref']
            re = 2500*math.hypot(up,1.e-4)
            check(p['in_Re_range']==(bounds[0]<=re<=bounds[1]),'Re indicator')
            check(abs(p['q']+sum(r['q'] for r in out))<1.e-13,'mass')
            for r,ratio in zip(out,(.84,.68)):
                u = r['q']/r['Aref']
                cosine = math.cos(math.radians(r['angle_deg']))
                d = ratio**2/r['design_fraction']
                kv = (u*u+up*up-2*u*up*cosine+1.e-8*(1+d*d-2*d*cosine))/(u*u+1.e-8)
                value = (beta[0]+beta[1]*kv+beta[2]*up*up/(u*u+1.e-8)
                         +beta[3]*(1/ratio-1)**2+beta[4]*800/re)
                errors.append(abs(r['K']-value))
                check(r['loss_power']>=0 and abs(r['dp']-500*value*u*abs(u))<1.e-5,'loss work')
        check(max(errors)<1.e-7,'stage K')
        print(name,'maximum coupled K discrepancy',max(errors))
        run(name,txt.replace('lossReRange: [','lossReRange: [-'),'invalid lossReRange')


if __name__=='__main__':
    drag()
    front_tests()
    switches()
    loops()
    calibration()
