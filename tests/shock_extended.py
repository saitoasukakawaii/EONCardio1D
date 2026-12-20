"""Reproducible spatial, front-lineage, CFD and valve checks, using the built CLI."""
import csv
import math
from statistics import mean
from shock_coupled import balance, cycle, check, fixture, rows, simulate, run
import asymmetric

TUBES = [(.010, .008, 1., 1, 2, 'inlet: wall'),
         (.006, .005, 1.15, 2, 3, 'outletType: wall'),
         (.005, .004, .92, 2, 4, 'outletType: wall')]


def area(v, x):
    p, d = TUBES[v][:2]
    return math.pi*(p+(d-p)*x)**2


def network(n, scheme, ledger=False, pulse=None):
    # Cell averages of the disturbance, point samples of the static wall.
    lines = ['outputDir: results-smooth-tree', 'blood: {rho: 1000, mu: 0}',
             f'solver: {{scheme: {scheme}, cellLedger: {str(ledger).lower()}, '
             'Period: 0.85, Ccfl: 0.35, cycles: 1}', 'network:']
    for v,(p,d,scale,sn,tn,bc) in enumerate(TUBES):
        lines.extend([f'  - label: v{v}', f'    sn: {sn}', f'    tn: {tn}', f'    Rp: {p}',
                      f'    Rd: {d}', '    L: 1', f'    E: {15000*scale**2}', '    hR: 0.1',
                      f'    M: {n}', f'    {bc}'])
        if v:
            continue
        lines.append('    shockRegions:')
        for i in range(n):
            def val(x):
                if pulse is not None:
                    return pulse(x,area(v,x))
                a = .005*math.sin(2*math.pi*(x-.15))**8 if .15 < x < .65 else 0.
                return area(v,x)*((1+a)**4-1), area(v,x)*(1+a)**4*4*a
            z = [val((i+.5+s*x)/n) for x in (.4305681557970263,.1699905217924281) for s in (-1,1)]
            delta, q = (.1739274225687269*(a+b)+.3260725774312731*(c+e) for a,b,c,e in zip(*z))
            lines.append(f'      - {{from: {i}, A: {delta+area(v,(i+.5)/n)}, Q: {q}}}')
    return '\n'.join(lines)+'\n'


def self_errors(fields):
    return [sum(abs(c-.5*(l+r)) for c,l,r in zip(a,b[::2],b[1::2]))/sum(map(abs,a))
            for a,b in zip(fields,fields[1:])]


def orders(key, err, minimum):
    rates = [math.log2(a/b) for a,b in zip(err, err[1:])]
    print(key, 'errors', err, 'orders', rates)
    check(min(rates[-2:]) > minimum, key)


def audit_entropy(root,s,cells):
    # Check every balance and reconstruct final-cell entropy independently
    # from degree-four polynomials in a primitive of the cell averages.
    count = 0
    last = {}
    defect = total = 0.
    n = len(cells)//3
    for r in rows(root,'cell_entropy'):
        v, j = int(r['vessel']), int(r['j'])
        check(r['integrated'] and r['A'] > 0 and 0 <= r['viscosity'] <= .25, 'smooth branch')
        if (v,j) in last:
            check(last[v,j]['eta1'] == r['eta0'], 'energy history')
        if j:
            check(last[v,j-1]['Gright'] == r['Gleft'], 'power not shared')
        if j == 0 or j == n-1:
            check(r['correctionL_W' if j == 0 else 'correctionR_W'] == 0, 'boundary correction')
        flux = r['dt']*(r['Gright']-r['Gleft'])
        defect = max(defect, r['dx']*(r['eta1']-r['eta0']) + flux + r['drag_J'])
        total += flux
        count += 1
        last[v,j] = r
    check(count == s['steps']*len(cells) and defect < 1.e-14 and abs(total)<1.e-12, 'cell power')
    stages = list(rows(root,'shock_nodes'))
    check(len(stages)==12*s['steps'] and set(r['stage'] for r in stages)==set(range(4)), 'RK stages')
    for i in range(0,len(stages),3):
        a = stages[i:i+3]
        check(abs(sum(x['q'] for x in a)) < 1.e-13 and abs(sum(x['q']*x['H'] for x in a))<1.e-10,
              'junction balance')
    def evaluate(z, x):
        # Derivative of the Lagrange interpolant on the six cell edges.
        result = 0.
        value = 0.
        for i,a in enumerate(z,1):
            value += a
            for h in range(6):
                if h == i:
                    continue
                result += value/(i-h)*math.prod((x-j)/(i-j) for j in range(6) if j not in (i,h))
        return result
    for (v,j),r in last.items():
        base = max(0,min(j-2,n-5))
        z = cells[v*n+base:v*n+base+5]
        delta = [c['A']-area(v,c['x']) for c in z]
        flow = [c['Q'] for c in z]
        eta = 0.
        for side,w in ((0,1),(.5,4),(1,1)):
            x = j-base+side
            a0 = area(v,(j+side)/n)
            a, q = a0+evaluate(delta,x), evaluate(flow,x)
            k = 2000*TUBES[v][2]**2
            eta += w*(500*q*q/a+k*a0*(2*((a/a0)**1.5-1)/3-(a/a0-1)))/6
        check(abs(eta-r['eta1']) < 1.e-14,'integrated potential and kinetic energy')
    print('junction ledger cells, max defect [J], min area',count,defect,s['min_A'])


def spatial():
    simulate('smooth-tree', audit=audit_entropy)
    for scheme in ('cell_entropy_smooth','cell_entropy_rk4'):
        fields = []
        for n in (50,100,200,400):
            s, a, y, log, _ = run('smooth-tree', network(n,scheme))
            check(all(max(abs(c['Q']) for c in y if c['vessel']==v)>1.e-7 for v in (1,2)), 'no transmission')
            if scheme.endswith('rk4'):
                check(len(log) == s['steps']*12 and not s['retries'], 'unexpected fallback')
            fields.append(([c['A']-area(int(c['vessel']),c['x']) for c in y],[c['Q'] for c in y]))
        for key,f in zip(('dA','Q'),zip(*fields)):
            orders(scheme+' '+key, self_errors(f), 3.4 if scheme.endswith('rk4') else .5)
    # A true step must use the established local shock path.
    text = fixture('J3-patch').replace('cell_entropy_patch','cell_entropy_rk4').replace(
        'shockTime: ssprk2, shockSpace: hybrid_weno5, ', '').replace('cellLedger: true','cellLedger: false')
    _, y = simulate('J3-patch',text)
    over = max((r['A']-.000099)/(.00018074580009349496-.000099)-1 for r in y if .01<r['x']<.03)
    print('J3 upper overshoot',over)
    check(over<1.1e-5, 'J3 fallback')


def wave(n, space):
    a0 = math.pi*.01**2

    def mean_cell(i, t):
        def state(x):
            z = x
            for _ in range(24):
                d = .012*math.sin(2*math.pi*(z-.15))**8 if .15 < z < .65 else 0.
                z = x-(1+5*d)*t
            a = a0*(1+d)**4
            return a, 4*d*a
        values = [state((i+.5+side*shift)/n) for shift in (.4305681557970263, .1699905217924281)
                  for side in (-1, 1)]
        return tuple(.1739274225687269*(a+b)+.3260725774312731*(c+d) for a,b,c,d in zip(*values))

    config = f"""blood: {{rho: 1000, mu: 0}}
solver: {{scheme: godunov_piecewise, shockTime: implicit_midpoint, shockSpace: {space}, nsteps: {n*n//64}, Period: 0.08, cycles: 1}}
outputDir: results-wave
circulation:
  period: 0.8
  chambers:
    - {{name: A, volume: 0.0001, V0: 0.0001, E: 5000000}}
    - {{name: B, volume: 0.0001, V0: 0.0001, E: 5000000}}
  links:
    - {{from: B, to: A, R: 1000000}}
network:
  - label: pulse
    sn: 1
    tn: 2
    R0: 0.01
    L: 1
    E: 15000
    hR: 0.1
    M: {n}
    inlet: circulation
    proximalChamber: A
    outletType: circulation
    distalChamber: B
    shockRegions:
"""
    for i in range(n):
        a,q = mean_cell(i,0.)
        config += f'      - {{from: {i}, A: {a}, Q: {q}}}\n'
    s, y = simulate('wave', config)
    return [sum(abs(r[k]-mean_cell(j, .08)[i]) for j, r in enumerate(y))/(n*a0)
            for i, k in enumerate(('A','Q'))]


def lineage(root,s,cells):
    def load(kind):
        with (root/f'shock_{kind}.csv').open() as f:
            return list(csv.DictReader(f))
    events = load('lineage')
    points = list(rows(root, 'shock_fronts'))
    pieces = load('segments')
    check(all(float(e['t1']) >= float(e['t0']) for e in pieces), 'backwards front time')
    check(max(r['momentum_error'] for r in points)<.24, 'shock residual')
    chain = {}
    for e in pieces:
        i = int(e['id'])
        if i in chain:
            check(chain[i]==(e['t0'],e['x0']), 'disconnected track')
        chain[i] = e['t1'],e['x1']
    check(not any(e['kind']=='lost' for e in events), 'lost shock')
    return events, [r for r in points if r['step']==s['steps']], cells


def fronts():
    def du(a,b):
        return math.sqrt(2*(a**1.5-b**1.5)*(a-b)/(3*a*b))
    u2 = du(2,1)
    u4 = u2+du(4,2)
    meet = .04/(2*u4-3*u2)
    errors = []
    for n in (240,480,960):
        text = fixture('merge').replace('M: 480', f'M: {n}').replace('from: 80,', 'from: MARK,')
        text = text.replace('from: 160,', f'from: {n//3},').replace('MARK',str(n//6))
        events, end, _ = simulate('merge',text,lineage)
        check([e['kind'] for e in events]==['birth','birth','merge'] and len(end)==1, 'merger count')
        m = events[-1]
        check({m['parent'],m['other']}=={'1','2'} and int(m['child'])==end[0]['id'], 'parents')
        errors.append(abs(float(m['time'])-meet))
        if n == 480:
            mirror = text[:text.index('    shockRegions:')]+"""    shockRegions:
      - {from: 0, A0: 0.0001, beta: 2000, ratio: 1}
      - {from: 320, A0: 0.0001, beta: 2000, ratio: 2, u: -0.7806892520386906}
      - {from: 400, A0: 0.0001, beta: 2000, ratio: 4, u: -1.709090465169254}
"""
            rev, last, _ = simulate('merge',mirror,lineage)
            check([e['kind'] for e in rev] == ['birth','birth','merge'] and len(last)==1 and
                  last[0]['family']==-1 and abs(float(rev[-1]['time'])-float(m['time'])) < 1.e-10 and
                  abs(last[0]['x_m']+end[0]['x_m']-.24) < 1.e-10, 'reflected collision')
        check(abs(float(m['x_m'])-.08-2*u2*meet) < 10*.24/n, 'merge location')
    print('analytic collision [s], numerical detection errors [s]',meet,errors)
    check(all(b < .65*a for a,b in zip(errors, errors[1:])), 'merge time convergence')
    for name in ('front-split','merge-split'):
        events, end, y = simulate(name,audit=lineage)
        arrival, = [e for e in events if e['kind']=='arrival']
        out = [e for e in events if e['kind']=='transmit']
        check(len(out)==2 and {int(r['child']) for r in out}=={p['id'] for p in end}, 'lineage')
        check(all(r['node']=='2' and r['parent']==arrival['parent'] and r['time']==arrival['time']
                  and float(r['time']) <= float(r['observed_at'])
                  for r in out), 'wrong node or ancestor')
        check({p['vessel'] for p in end}=={1,2} and min(p['x_m'] for p in end)>.03, 'both legs')
        if name=='front-split':
            check(abs(float(arrival['time'])-.05/(4*math.sqrt(3.5)/3))<.0001,'arrival time')
        else:
            merge, = [e for e in events if e['kind']=='merge']
            check(merge['child']==arrival['parent'], 'not the merged shock')
            _, ref = simulate(name,fixture(name).replace('frontTracking: {halfWidth: 10, minJump: 0.2},',''))
            check(y==ref,'tracking changed the solution')
        print(name,'arrival [s], final positions [m]',arrival['time'],[r['x_m'] for r in end])


def loss():
    source = asymmetric.HERE/'asymmetric_sections.csv'
    raw = asymmetric.read_sections(asymmetric.HERE/'asymmetric_snapshots.zip')
    with source.open() as f:
        stored = list(csv.DictReader(f))
    check(len(stored) == len(raw) == 38*30, 'snapshot count')
    for row, saved in zip(raw, stored):
        check(row['case'] == saved['case'] and
              all(math.isclose(x, float(saved[k]), rel_tol=1.e-12, abs_tol=1.e-15)
                  for k, x in row.items() if k != 'case'), 'snapshot reduction')
    data, rejected = asymmetric.extract(source)
    b = asymmetric.report(data,rejected)
    check(len(data)==74 and len(rejected)==13, 'incomplete sweep')
    with (asymmetric.HERE/'asymmetric_excluded.csv').open() as f:
        check([(r['case'], r['reason']) for r in csv.DictReader(f)] ==
              [(r['case'], r['reason']) for r in rejected], 'exclusion list')
    train = {r['geometry'] for r in data if r['group']=='train'}
    test = [r for r in data if r['group']=='test']
    check(not train.intersection(r['geometry'] for r in test) and len(test)>=16, 'geometric leakage')
    check(mean(r['error'] for r in test)<.15 and max(r['Re'] for r in data)>1000, 'high-Re validation')
    check(len([r for r in data if r['group']=='mesh'])>=6,'no mesh repeat')
    with (asymmetric.HERE/'asymmetric_fit.csv').open() as f:
        saved = list(csv.DictReader(f))
    check(len(saved)==len(data) and all(abs(float(x['K_model'])-y['K_model']) < 1.e-8
                                       for x,y in zip(saved,data)), 'stale fit')
    _,_,_,log,_ = run('asymmetric')
    peak = 0.
    for i in range(0,len(log),3):
        parent, *legs = log[i:i+3]
        up = -parent['q']/parent['Aref']
        eps = 1.e-4
        Re = 2500*math.hypot(up,eps)
        check(abs(Re-parent['Re_eff'])<1.e-8 and parent['in_Re_range'], 'Re convention')
        check(abs(parent['q']+sum(r['q'] for r in legs))<1.e-13, 'node imbalance')
        for z,r in zip(legs,(.84,.68)):
            u = z['q']/z['Aref']
            c = math.cos(math.radians(z['angle_deg']))
            d = r*r/z['design_fraction']
            design = 1+d*d-2*d*c
            kv = (u*u+up*up-2*u*up*c+eps**2*design)/(u*u+eps**2)
            K = b[0]+b[1]*kv+b[2]*up**2/(u*u+eps**2)+b[3]*(1/r-1)**2+b[4]*800/Re
            check(abs(K-z['K'])<1.e-7 and abs(z['dp']-500*K*u*abs(u))<1.e-5 and z['loss_power']>=0,'K trace')
            peak = max(peak,abs(K-z['K']))
    print('max coupled K discrepancy',peak)
    run('asymmetric',fixture('asymmetric').replace('Deg: 35','Deg: 10'),'geometry range')


def timing():
    def audit(root,s,cells):
        h,loop = balance(root,s,cells)
        ev = list(rows(root,'shock_events'))
        check([(r['is_port'],r['index'],r['opens']) for r in ev] ==
              [(0,6,0),(0,3,1),(1,0,1),(1,0,0),(0,3,0),(0,6,1)], 'hidden pressure excursion')
        check(all(0 < r['t_right']-r['t_left'] <= 1.00001e-9 and
                  r['t_left']<=r['t_root']<=r['t_right'] for r in ev), 'switch bracket')
        check(abs(math.fsum(r['dt'] for r in h)-.012)<1.e-14,'event time')
        return [r['t_root'] for r in ev],len(h),int(h[-1]['macro'])
    def solve(n,m):
        text = fixture('precision-switch').replace('nsteps: 1,', f'nsteps: {n},').replace(
            'eventSubdivisions: 192', f'eventSubdivisions: {m}' if m else '')
        roots, steps, macro = simulate('precision-switch',text,audit)
        check(macro==n, 'missing macro endpoints')
        return roots,steps
    exact,_ = solve(4096,0)
    errors=[]
    for m in (0,96,192):
        times,count = solve(1,m)
        errors.append(max(abs(a-b) for a,b in zip(times,exact)))
        print('valves resolution, substeps, max deviation vs 4096 [s]',m,count,errors[-1])
    check(errors[-1] < 2.e-8 and errors[-1]<.35*errors[1] and errors[-1]<errors[0]/100, 'event refinement')
    print('event times [s]',times)


def check_fv(root,s,cells):
    h,l = balance(root,s,cells)
    check(max(x['courant'] for x in h)>2 and s['steps']==12, 'large time step')
    block = list(rows(root,'shock_implicit_cells'))
    check(len(block)==len(cells)*len(l), 'missing high-order residual')
    for j,r in enumerate(block):
        b = l[j//len(cells)]
        for k in ('A','Q'):
            check(abs(r[k+'_mid']-.5*(r[k+'0']+r[k]))<1.e-14, 'implicit state')
            flux = (r['left_'+k]-r['right_'+k])/r['dx']
            rhs = flux + (r['source_Q'] if k=='Q' else 0)
            check(abs(r[k]-r[k+'0']-b['dt']*rhs)<1.e-16, 'midpoint flux')
        if r['j']==0 and r['vessel']==0:
            check(abs(r['left_A']+b['port_0'])<1.e-16, 'coupled high-order boundary')
    print('high-order tree peak Courant, scaled residual',max(x['courant'] for x in h),max(x['residual'] for x in h))


if __name__=='__main__':
    spatial()
    fronts()
    loss()
    timing()
    simulate('fv4-tree', audit=check_fv)
    simulate('fv4-cycle', audit=cycle)
    for space in ('constant','fv4'):
        values = [wave(n,space) for n in (32,64,128,256)]
        for key,err in zip(('A','Q'),zip(*values)):
            orders('midpoint '+space+' '+key,err,3.8 if space=='fv4' else .7)
