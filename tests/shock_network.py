"""Independent graph energy, critical balance, junction and time-order checks."""
from pathlib import Path
import csv
import math
import os
import subprocess
import tempfile

from shock_cli import exe, fixture, check


def run(name, text=None, error=None):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        dest = work/('results-'+name)
        (work/'in.yaml').write_text(text or fixture(name), encoding='utf8')
        job = subprocess.run([exe,'-i','in.yaml'], cwd=work, text=True, capture_output=True,
                             env=dict(os.environ, OMP_NUM_THREADS='1'), timeout=90)
        if error:
            check(job.returncode and error in job.stderr, job.stderr)
            check(not (dest/'shock_summary.csv').exists(), 'invalid trial published')
            return
        check(job.returncode == 0, job.stderr)

        def read(kind):
            path = dest/f'shock_{kind}.csv'
            if not path.exists():
                return []
            with path.open(encoding='utf8') as f:
                rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
            check(all(math.isfinite(v) for row in rows for v in row.values()),'nonfinite output')
            return rows

        s, = read('summary')
        a, = read('advanced')
        y = read('cells')
        check(s['min_A']>0 and s['max_mass_error']<1.e-10*s['volume0'],'area / volume')
        check(s['low_order_steps']==0,'whole-step downgrade')
        return s,a,y,read('nodes'),read('sdirk')


def self_order(fields):
    errors = []
    for coarse,fine in zip(fields, fields[1:]):
        errors.append(sum(abs(c-.5*(l+r)) for c,l,r in zip(coarse,fine[::2],fine[1::2]))/sum(coarse))
    return errors, [math.log2(a/b) for a,b in zip(errors,errors[1:])]


def taper(scheme='network_entropy'):
    fields=[]
    limited=0
    for n in (50,100,200,400):
        lines=['outputDir: results-test','blood: {rho: 1000, mu: 0}',
               'solver: {scheme: '+scheme+', Period: 0.12, Ccfl: 0.35, cycles: 1}',
               'network:', ' - label: wave', '   sn: 1', '   tn: 2', '   Rp: 0.010',
               '   Rd: 0.008', '   L: 1', '   E: 15000', '   hR: 0.1',
               f'   M: {n}', '   inlet: wall','   outletType: wall','   shockRegions:']
        for i in range(n):
            x=(i+.5)/n
            d=.04*math.sin(2*math.pi*(x-.15))**8 if .15<x<.65 else 0.
            lines.append(f'    - {{from: {i}, ratio: {(1+d)**4}, u: {4*d}}}')
        s,a,y,_,_=run('test','\n'.join(lines))
        check(a['max_network_defect_J']<1.e-12 and 0<=a['min_theta']<=1,'entropy control')
        limited+=a['limited']
        print('taper',n,a['min_theta'],a['limited'],a['max_network_defect_J'])
        fields.append([r['A'] for r in y])
    errors,orders=self_order(fields)
    print('taper self convergence',errors,orders)
    check(orders[-1]>1.8 and limited>0, 'taper convergence or inactive limiter')
    return orders


def graph_energy():
    # Reconstruct each wall's energy independently, including the offset term.
    def total(cells, pressure=None):
        total=0.
        for row in cells:
            i,v,x=row['j'],row['vessel'],row['x']
            if v==0:
                a0,k,pe=(1.e-4,2000.,0.) if i<60 else (.000085,2800.,65.)
            elif v==1:
                radius=.004-.0005*x/.08
                a0,k,pe=math.pi*radius**2,19500*.0004/(.75*radius),50.
            else:
                a0,k,pe=math.pi*.0032**2,3200.,-20.
            area,q=row['A'],row['Q']
            if pressure is not None:
                p=pressure if v==0 and i<30 else 0.
                area,q=a0*(1+(p-pe)/k)**2,0.
            else:
                check(abs(pe+k*(math.sqrt(area/a0)-1)-row['P'])<1.e-7,'wall law')
            ratio=area/a0
            total+=.001*(500*q*q/area+k*a0*(2*(ratio**1.5-1)/3-(ratio-1))+pe*(area-a0))
        return total
    base=fixture('network-entropy')
    for amplitude in (0,180,820):
        s,a,y,nodes,_=run('network-entropy',base.replace('Pinit: 180',f'Pinit: {amplitude}'))
        before,after=total(y,amplitude),total(y)
        supply=a['network_supply_J']
        loss=sum(r['weight']*r['q']*r['dp'] for r in nodes)
        check(abs(loss+supply)<1.e-12 and abs(loss-a['node_loss_J'])<1.e-14,'internal power')
        check(a['max_network_defect_J']<1.e-12 and after+a['friction_loss_J']<=before+supply+1.e-11,'graph energy')
        if amplitude:
            check(loss>0 and min(max(abs(r['Q']) for r in y if r['vessel']==j) for j in (1,2))>1.e-7,
                  'wave must reach both branches')
        else:
            check(max(abs(r['Q']) for r in y)<1.e-14,'heterogeneous rest')
        print('graph',amplitude,'energy drop, friction, node loss, defect, mass error',
              before-after,a['friction_loss_J'],loss,a['max_network_defect_J'],s['max_mass_error'])
    run('network-entropy',base.replace('weno5','constant'),error='network_entropy requires')
    _,a,y,_,_=run('moving',fixture('moving').replace('ghr_hll','network_entropy'))
    dq=max(abs(r['Q']-2.e-5) for r in y)
    dh=max(abs(r['P']+525*(r['Q']/r['A'])**2-11000) for r in y)
    check(dq<1.e-13 and dh<1.e-6,'moving heterogeneous equilibrium')
    print('graph moving equilibrium max Q, head errors',dq,dh)
    s,a,y,nodes,wk=run('network-sdirk')
    check(len(wk)==2*s['steps'] and len(nodes)==6*s['steps'],'two loads and one branch')
    check(a['max_network_defect_J']<1.e-12 and a['max_wk_energy_residual']<1.e-14,'coupled balance')
    check(len({r['terminal'] for r in wk if abs(r['pc'])>1.})==2,'pulse did not reach both loads')
    print('network + two SDIRK loads, steps, volume, maximum work errors',
          s['steps'],s['max_mass_error'],a['max_wk_energy_residual'])


def critical():
    # Check both half-cell Bernoulli balances without calling the C++ reference builder.
    # Traverse in the flow direction, reconstruct H on both sides of the control.
    for name in ('sonic','jump'):
        for sign in (1,-1):
            for n in (50,100,200):
                base=fixture(name).replace('M: 100',f'M: {n}').replace(': 50}',f': {n//2}}}')
                base=base.replace('sonicFace: 50,',f'sonicFace: {n//2},')
                text=base.replace('Q: 0.0001',f'Q: {sign*.0001}')
                s,a,y,_,_=run(name,text)
                if sign<0:
                    y.reverse()
                dx=.2/n
                cf=-8*math.pi*.001/1000
                left,right=[],[]
                for j,r in enumerate(y):
                    check(abs(r['Q']-sign*1.e-4)<1.e-14,'nonconstant flow')
                    fast=abs(r['Q']/r['A'])>r['c']
                    check(fast==((j>=n//2)==(name=='sonic')),'wrong critical branch')
                    h=r['P']+500*(r['Q']/r['A'])**2
                    half=500*dx*cf*1.e-4/r['A']**2
                    left.append(h-half)
                    right.append(h+half)
                error=max(abs(x-z) for i,(x,z) in enumerate(zip(right,left[1:]),1) if i!=n//2)
                check(error<1.e-7,'friction balance')
                up,down=right[n//2-1],left[n//2]
                if name=='sonic':
                    check(max(abs(up-1700),abs(down-1700))<1.e-7,'critical compatibility')
                else:
                    def momentum(h,fast):
                        lo,hi=(.05,1.) if fast else (1.,8.)
                        for _ in range(80):
                            r=.5*(lo+hi)
                            if (2000*(math.sqrt(r)-1)+500/r**2>h)==fast:
                                lo=r
                            else:
                                hi=r
                        return 1/r+(2/3)*r**1.5
                    check(up>down and abs(momentum(up,True)-momentum(down,False))<1.e-9,'stationary shock RH')
                print(name,sign,n,'max head mismatch, control heads',error,up,down)
    _,_,y,_,_=run('sonic',fixture('sonic').replace('inlet: transmissive','inlet: Q\n    inletValue: 0.000101'))
    check(abs(y[5]['Q']-1.e-4)>1.e-8,'reference must respond to perturbations')
    run('jump',fixture('jump').replace('jumpAt: 50','jumpAt: 100'),error='outside interior')


def losses():
    base=fixture('lossy')
    previous=-1.
    for factor in (0.,.5,1.):
        text=base
        for k in (.02,.002,.003):
            text=text.replace('loss_distal: '+str(k),'loss_distal: '+str(k*factor))
            text=text.replace('loss_proximal: '+str(k)+',','loss_proximal: '+str(k*factor)+',')
        s,a,y,rows,_=run('lossy',text)
        check(len(rows)==6*s['steps'] and 0<a['causal_splits']<s['junction_solves'],'staged split log')
        work=0.
        worst=0.
        for j in range(0,len(rows),3):
            rays=rows[j:j+3]
            check(abs(sum(x['q'] for x in rays))<1.e-13,'node mass')
            balance=0.
            for ray,k in zip(rays,(.02,.002,.003)):
                q=ray['q']
                drop=500*factor*k*abs(q)*q/ray['Aref']**2
                check(abs(drop-ray['dp'])<1.e-8 and ray['loss_power']>=0.,'local loss')
                balance+=(ray['H']+drop)*q+ray['constraint']
                work+=ray['weight']*q*drop
                if ray['split']:
                    check(abs(ray['H']+drop-ray['Hnode'])<1.e-6,'split head')
            worst=max(worst,abs(balance))
        check(worst<1.e-10 and abs(work-a['node_loss_J'])<1.e-13 and work>previous,'loss work balance')
        check(max(y[100:200],key=lambda r:r['P'])['P']>1000 and max(r['P'] for r in y[200:])>1000,'daughter shocks')
        previous=work
        print('loss multiplier',factor,'split count, work, max power residual',a['causal_splits'],work,worst)


def stiff_load():
    g=1-1/math.sqrt(2)
    for c in (1.e-11,1.e-13,1.e-15):
        text=fixture('sdirk').replace('1.0e-13',str(c))
        s,a,_,_,rows=run('sdirk',text)
        check(len(rows)==s['steps'],'rejected step in load history')
        pc=mass=excess=0.
        for x in rows:
            dt=x['dt']
            check(x['pc0']==pc,'capacitor ledger')
            for j in ('1','2'):
                check(abs(x['p'+j]-x['pc'+j]-5.e6*x['q'+j])<1.e-6,'impedance')
            k1=(x['q1']-x['pc1']/1.e7)/c
            k2=(x['q2']-x['pc2']/1.e7)/c
            mass=max(mass,abs(c*(x['pc1']-pc-g*dt*k1)),
                     abs(c*(x['pc2']-pc-dt*((1-2*g)*k1+g*k2))),
                     abs(c*(x['pc']-pc-.5*dt*(k1+k2))))
            work=.5*dt*(x['p1']*x['q1']+x['p2']*x['q2'])
            heat=.5*dt*(5.e6*(x['q1']**2+x['q2']**2)+(x['pc1']**2+x['pc2']**2)/1.e7)
            heat+=.5*c*dt**2*(g-.25)*(k1-k2)**2
            excess=max(excess,abs(work-heat-.5*c*(x['pc']**2-pc**2)))
            pc=x['pc']
        check(mass<1.e-19 and excess<1.e-14 and abs(pc-728.56)<1.,'stiff load ledger')
        print('SDIRK2 stiff',c,'max dt/tau, Pc, volume, work errors',
              max(x['dt'] for x in rows)/(1.e7*c),pc,mass,excess)


def time_order():
    values=[]
    for n in (24,48,96,192,384,1536):
        text=fixture('sdirk-order').replace('nsteps: 48',f'nsteps: {n}')
        s,a,y,_,w=run('sdirk-order',text)
        check(s['steps']==n and len(w)==n and not s['retries'], 'fixed step count')
        values.append((w[-1]['pc'], [x['P'] for x in y]))
    pc,p=values.pop()
    for name,err in [('Pc',[abs(x-pc) for x,_ in values]),
                     ('pressure',[sum(abs(x-y) for x,y in zip(p,q))/len(p) for _,q in values])]:
        orders=[math.log2(a/b) for a,b in zip(err,err[1:])]
        check(min(orders)>1.85 and max(orders)<2.2,'time refinement')
        print('SDIRK2',name,err,orders)


if __name__=='__main__':
    taper()
    graph_energy()
    critical()
    losses()
    stiff_load()
    time_order()
