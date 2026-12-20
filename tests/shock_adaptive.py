"""Actual CLI refinement studies for the mixed FV, curved fronts and GL4 paths."""
import csv
import math
from shock_verified import (check, drag_case, field, fixture, loop_case, orders,
                            rows, self_errors, simulate)


def adaptive():
    def audit(root, s, cells):
        last, right, per_step = {}, {}, {}
        ends = {r['vessel']:r['j'] for r in cells}
        defect = loss = 0.
        n = 0
        for r in rows(root, 'cell_entropy'):
            n += 1
            v, i, j = r['vessel'], r['step'], r['j']
            if (v,j) in last:
                check(last[v,j] == r['eta0'], 'discontinuous entropy at a mask change')
            last[v,j] = r['eta1']
            if j:
                check(right[v] == r['Gleft'], 'nonconservative power')
            else:
                check(r['correctionL_W'] == 0, 'left terminal correction')
            if ends[v]==j:
                check(r['correctionR_W'] == 0, 'right terminal correction')
            right[v] = r['Gright']
            check(r['A'] > 0 and r['drag_J'] >= 0 and 0 <= r['viscosity'] <= .25, 'positivity')
            loss += r['drag_J']
            err = r['dx']*(r['eta1']-r['eta0']) + r['drag_J'] + r['dt']*(r['Gright']-r['Gleft'])
            defect = max(defect, err)
            if v == 0:
                per_step.setdefault(i, []).append(int(r['integrated']))
        mixed = sum(0 < sum(m) < len(m) for m in per_step.values())
        check(n == s['steps']*len(cells) and defect < 2.e-16, 'local inequality')
        check(mixed > .95*s['steps'] and len(set(map(tuple,per_step.values()))) > 6, 'static mask')
        if root.name == 'results-adaptive-tree':
            check(loss > 0, 'no drag')
        print(root.name, 'mixed/steps, defect, drag, min A', mixed, len(per_step), defect, loss, s['min_A'])

    for name in ('adaptive-tree', 'adaptive-J3'):
        simulate(name, audit=audit)
    results = []
    for n in (100,200,400,800):
        s, y = simulate('smooth-tree', drag_case(n, 'cell_entropy_adaptive'))
        check(not s['retries'], 'smooth restart')
        results.append(field(y))
    for key, f in zip(('dA','Q'),zip(*results)):
        orders('adaptive '+key,self_errors(f),3.5)


def gauss(n, steps):
    text = loop_case(n).replace('implicit_midpoint','implicit_gauss4')
    text = text.replace(f'nsteps: {n*n//12},',f'nsteps: {steps},')
    text = text.replace('circulation:\n','circulation:\n  eventTolerance: 1.e-10\n  eventSamples: 8\n')
    text = text.replace('from: C, to: D, R: 1200000','from: C, to: D, R: 1200000, valve: true')
    return text.replace('name: D, volume: 0.00018',f'name: D, volume: {.00018+1.e-8}')


def stages(root,s):
    h = list(rows(root,'shock_implicit'))
    y = list(rows(root,'shock_loop'))
    check(s['steps'] == len(h) == len(y)//2 and len(y)%2 == 0, 'trial published')
    for j,r in enumerate(y):
        b = h[j//2]
        check(r['time'] == b['time'] and r['dt'] == b['dt'] and r['stage'] == j%2, 'stage')
        c = .5 + (2*(j%2)-1)*math.sqrt(3)/6
        check(abs(r['stage_time']-b['time']+(1-c)*b['dt']) < 1.e-14, 'collocation')
        check(b['residual'] <= 2.e-12 and r['closure_Pa'] < 1.e-5, 'coupled solve')
        check(abs(r['total_error']) < 1.e-14, 'loop volume')
    return h,y,list(rows(root,'shock_events'))


def gauss_fields(root,s,cells):
    h,y,events = stages(root,s)
    event, = events
    check((event['is_port'],event['index'],event['opens'])==(0,1,1), 'C-D opening')
    check(0 < event['t_right']-event['t_left'] <= 1.00001e-10, 'time bracket')
    size = h[-1]['macro']/12
    # Common physical windows; an event can split a macro step many times.
    q = [math.fsum(.5*r['dt']*r[f'port_{i}'] for j,r in enumerate(y)
                   if a*size < h[j//2]['macro'] <= (a+1)*size) for i in range(3) for a in range(12)]
    v = [.00018+(1.e-8 if k=='D' else 0.) for k in 'ABCDEFGH']
    start = v[:]
    for j,b in enumerate(h):
        for r in y[2*j:2*j+2]:
            f = [r[f'link_{k}'] for k in range(7)]
            a,c,d = (r[f'port_{k}'] for k in range(3))
            for i,z in enumerate([a+f[-1], c+d-f[0], *(u-w for u,w in zip(f,f[1:]))]):
                v[i] += .5*b['dt']*z
        check(max(abs(v[i]-y[2*j]['V_'+k]) for i,k in enumerate('ABCDEFGH')) < 1.e-15, '0D balance')
    d = [a-b for a,b in zip(v,start)]
    check(min(map(abs,d))>1.e-12 and all(max(map(abs,q[i:i+12]))>1.e-9 for i in (0,12,24)), 'inactive')
    return [*field(cells),q,d,[event['t_root']]]


def ledger(root,s,cells):
    h,_,_ = stages(root,s)
    count = 0
    for r in rows(root,'shock_implicit_cells'):
        b = h[count//len(cells)]
        count += 1
        check(r['time']==b['time'] and r['A']>0, 'trial state')
        for k in ('A','Q'):
            rhs = (r['left_'+k]-r['right_'+k])/r['dx'] + (r['source_Q'] if k=='Q' else 0.)
            check(abs(r[k]-r[k+'0']-b['dt']*rhs)<1.e-17, 'Gauss FV balance')
    check(count == len(h)*len(cells), 'missing FV data')


def closed():
    from shock_network import run
    run('gauss-tree',fixture('gauss-tree').replace('fv4_port','fv4'),'implicit_gauss4 requires fv4_port')
    run('reflect-tree',fixture('reflect-tree').replace('refine: true','refine: false'),
        'accelerated requires refine')
    run('adaptive-J3',fixture('adaptive-J3').replace('M: 300','M: 4').split('    shockRegions:')[0],
        'needs M >= 5')
    simulate('gauss-tree',audit=ledger)
    for space in (False,True):
        results = [simulate('port-tree',gauss(n if space else 48,4*n),gauss_fields,240)
                   for n in (24,48,96,192)]
        for key,f in zip(('dA','Q','ports','volumes','event'),zip(*results)):
            err = self_errors(f) if space and key in ('dA','Q') else [
                sum(abs(i-j) for i,j in zip(a,b))/sum(map(abs,a)) for a,b in zip(f,f[1:])]
            orders(('space+time ' if space else 'time ')+key,err,3. if space and key=='event' else 3.7)
            check(math.log2(err[-2]/err[-1])>3.7, 'asymptotic order')
    for name,count in [('gauss-switch',6),('gauss-cycle',8)]:
        def audit(root,s,cells):
            h,y,e = stages(root,s)
            check(len(e)==count and all(r['gap_left_Pa']*r['gap_right_Pa']<=0 for r in e),'valve events')
            check(all(a['t_root'] < b['t_root'] for a,b in zip(e,e[1:])), 'event order')
            if count==6:
                check(h[-1]['macro']==1 and [a['index'] for a in e]==[6,3,0,0,3,6],'single macro')
            print(name, len(h), 'substeps, valve times', [a['t_root'] for a in e])
        simulate(name,audit=audit)



def fronts():
    def read(root,key):
        with (root/('shock_'+key+'.csv')).open() as f:
            return list(csv.DictReader(f))

    def paths(root):
        stream = read(root,'fitted_paths')
        start,end = {},{}
        for r in stream:
            k = r['id']
            a,b = (r['t0'],r['x0']), (r['t1'],r['x1'])
            check(float(b[0])>float(a[0]) and end.get(k,a)==a, 'path gap')
            start.setdefault(k,a)
            end[k] = b
        return stream,start,end

    def merge(root,s,cells):
        e, = read(root,'fitted_events')
        _,begin,end = paths(root)
        point = e['time'],e['x_m']
        check(e['kind']=='merge' and end[e['parent']]==point==end[e['other']]==begin[e['child']], 'merger')
        h = [r['s_RH'] for r in rows(root,'shock_fronts') if int(r['id'])==1]
        check(max(h)-min(h) > .01, 'unchanged speed')
        return [float(e[k]) for k in ('raw_time','time','x_m')]

    values = []
    for n in (240,480,960,1920,3840):
        text = fixture('braking-merge').replace('M: 480',f'M: {n}').replace('from: 80,','from: MARK,')
        text = text.replace('from: 160,',f'from: {n//3},').replace('MARK',str(n//6))
        values.append(simulate('braking-merge',text,merge,240))
    _,t,x = values[-1]
    print('merge reference N=3840 [s,m]',t,x)
    for raw,fit,pos in values[:-1]:
        print('merge raw/fitted error [s] and position error [m]',abs(raw-t),abs(fit-t),abs(pos-x))
        check(abs(fit-t)<.2*abs(raw-t) and abs(pos-x)<.001, 'merge accuracy')
    check(abs(values[2][1]-t)<5.e-6,'merge refinement')

    def crossing(path,j,x,child):
        for r in path:
            if int(r['vessel']) != j or r['id'] != child:
                continue
            a,b = float(r['x0']),float(r['x1'])
            if j==0 and b>=a:
                continue  # the incident shock traverses the same stations first
            if (x-a)*(x-b)<=0 and a!=b:
                t = float(r['t0'])
                return t+(x-a)*(float(r['t1'])-t)/(b-a)
        raise AssertionError('missing station')

    def reflect(root,s,cells):
        e = read(root,'fitted_events')
        path,begin,end = paths(root)
        check([r['kind'] for r in e]==['arrival','transmit','transmit','reflect'], 'node lineage')
        a = e[0]
        for r in e[1:]:
            check(a['parent']==r['parent'] and end[r['parent']][0]==r['time']==a['time'], 'parent')
            check(begin[r['child']]==(r['time'],r['x_m']), 'child')
            check((float(end[r['child']][1])-float(r['x_m'])<0)==(r['kind']=='reflect'), 'direction')
        child = {int(r['vessel']):r['child'] for r in e[1:]}
        return [[float(a[key])]+[crossing(h,j,.1-x if j==0 else x,child[j])
                for j in (0,1,2) for x in (.001,.002,.004,.01,.02)]
                for h,key in ((read(root,'segments'),'raw_time'),(path,'time'))]

    results = []
    for n in (100,200,400,800,1600):
        text = fixture('reflect-tree').replace('M: 200',f'M: {n}').replace('from: 100,',f'from: {n//2},')
        results.append(simulate('reflect-tree',text,reflect,240))
    reference = results[-1][1]
    print('junction reference N=1600 [s]',reference)
    for n,pair in zip((100,200,400,800),results):
        errors = []
        for y in pair:
            d = [abs(a-b) for a,b in zip(y,reference)]
            errors.append([d[0]]+[max(d[i:i+5]) for i in (1,6,11)])
        print(n, 'raw/fitted node and three station maxima [s]',errors)
        # c0 = 1 m/s. Limit the timing error to 5% of one cell transit.
        check(errors[1][0]<.05*errors[0][0] and max(errors[1])<.05*.1/n, 'junction precision')
        if n<=400:
            check(max(errors[1][1:]) < .25*max(errors[0][1:]), 'station precision')


def valve_cycle():
    # Stress case with nonsmooth activation and a valve directly at a port.
    # Report the measured order separately from the compatible pulse test.
    def collect(root,s,cells):
        h,y,e = stages(root,s)
        print('cycle cells, steps, events, peak volume drift',len(cells),s['steps'],len(e),
              max(abs(q['total_error']) for q in y))
        check([(int(r['index']),int(r['opens'])) for r in e] ==
              [(3,0),(0,0),(2,1),(6,1),(6,0),(2,0),(3,1),(0,1)],'valve order')
        check(all(0 < r['t_right']-r['t_left'] < 1.00001e-9 for r in e), 'cycle bracket')
        q = [math.fsum(.5*r['dt']*r[f'port_{i}'] for j,r in enumerate(y)
             if a*h[-1]['macro']/20<h[j//2]['macro']<=(a+1)*h[-1]['macro']/20)
             for i in range(3) for a in range(20)]
        return [[r[k] for r in cells] for k in ('A','Q')]+[
            q,[v for k,v in y[-1].items() if k.startswith('V_')],[r['t_root'] for r in e]]

    data = []
    for n in (10,20,40,80):
        text = fixture('gauss-cycle').replace('eventTolerance: 0.000002','eventTolerance: 1.e-9')
        text = text.replace('nsteps: 400',f'nsteps: {20*n}').replace('M: 20',f'M: {n}')
        data.append(simulate('gauss-cycle',text.replace('M: 12',f'M: {n*3//5}'),collect,300))
    for key,f in zip(('A','Q','ports','volumes','events'),zip(*data)):
        err = self_errors(f) if key in ('A','Q') else [
            sum(abs(i-j) for i,j in zip(a,b))/sum(map(abs,a)) for a,b in zip(f,f[1:])]
        print('four valves',key,'errors',err,'orders',[math.log2(a/b) for a,b in zip(err,err[1:])])
        check(err[-1] < .5*err[-2] and err[-1] < 2.e-4, 'four valve refinement')


if __name__=='__main__':
    adaptive()
    fronts()
    closed()
    valve_cycle()
