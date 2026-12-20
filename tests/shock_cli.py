"""Standard-library tests against the actual binary and its staged diagnostics."""
from pathlib import Path
import csv,math,os,subprocess,sys,tempfile
exe=Path(sys.argv[1]).resolve()
inputs=Path(__file__).resolve().parents[1]/'input/shock'
def check(cond,msg):
    if not cond:raise AssertionError(msg)
def launch(text,dest='results',error=''):
    with tempfile.TemporaryDirectory() as work:
        p=Path(work)
        (p/'in.yaml').write_text(text,encoding='utf8')
        env=dict(os.environ,OMP_NUM_THREADS='1')
        run=subprocess.run([exe,'-i','in.yaml'],cwd=p,capture_output=True,text=True,timeout=90,env=env)
        if error:
            check(run.returncode!=0 and error in run.stderr,run.stderr)
            check(not (p/dest/'shock_summary.csv').exists(),'published rejected trial')
            return
        check(run.returncode==0,run.stderr)
        def load(file):
            with open(p/dest/file,encoding='utf8') as f:
                return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
        s,=load('shock_summary.csv')
        y=load('shock_cells.csv')
        check(all(math.isfinite(x) for row in [s,*y] for x in row.values()),'nonfinite field')
        check(s['min_A']>0 and s['max_mass_error']<1e-11*s['volume0'],'mass/area')
        check(s['low_order_steps']==0,'unexpected first order fallback')
        return s,y
def fixture(name):return (inputs/(name+'.yaml')).read_text(encoding='utf8')
def steady():
    for method in ('ghr_hll','dot','godunov_piecewise'):
        s,y=launch(fixture('moving').replace('ghr_hll',method),'results-moving')
        dq=max(abs(v['Q']-2.e-5) for v in y)
        dp=max(abs(v['P']+525*(v['Q']/v['A'])**2-11000.) for v in y)
        print('moving',method,'max discharge/head error',dq,dp)
        check(dp<1.e-6 and dq<1.e-13,'moving equilibrium')
    for method in ('ghr_hll','dot','godunov_piecewise','entropy_llf'):
        text=fixture('bifurcation').replace('ghr_hll',method)
        if method=='entropy_llf':text=text.replace('characteristic','constant')
        s,y=launch(text,'results-bifurcation')
        check(s['junction_solves']==2*s['steps'] and s['max_junction_error']<2.e-14,'JRS mass')
        check(s['max_WK_error']<1.e-18 and y[-1]['Q']>1.e-9,'WK3 load')
        check(max(abs(x['Q']-z['Q'])for x,z in zip(y[40:80],y[80:]))<1.e-14,'branch symmetry')
        print('bifurcation',method,s['max_mass_error'],s['max_WK_error'])
    for n in ('A2','J2','J3'):
        s,y=launch(fixture(n),'results-'+n)
        check(len(y)==(300 if n=='J3' else 200),'mesh')
    s,y=launch(fixture('T1'),'results-T1')
    check(1e-8<max(abs(v['Q']) for v in y)<1.e-6,'rounded T1 residual wave')
    s,y=launch(fixture('WB'),'results-WB')
    check(max(abs(v['Q']) for v in y)<1.e-14,'exact stationary contact')
    strict=fixture('J2').replace('scheme: godunov_piecewise','scheme: godunov_piecewise\n  materialInterface: lossless_subcritical')
    launch(strict,'results-J2')
    launch(strict.replace('u: 1}', 'u: 15}'),'results-J2','subcritical')
    # The strong pulse stays away from the ends. Its entropy may only decrease.
    text=fixture('A2').replace('godunov_piecewise','entropy_llf').replace('weno5','constant').replace('ader3','ssprk2')
    s,y=launch(text,'results-A2')
    def energy(a,q):
        z=math.sqrt(a/.000314)
        return .5*q*q/a+.000314*20.005*(z-1)**2*(2*z+1)/3
    e0=100*(energy(.001,0)+energy(.0001,0))
    check(sum(energy(v['A'],v['Q']) for v in y)<e0,'entropy decay')
    launch(fixture('J2').replace('from: 60','from: 210'),'results-J2','shockRegions')
    launch(fixture('A2').replace('ader3','ader5'),'results-A2','shockTime')
    launch(fixture('J2').replace('godunov_piecewise','legacy'),'results-J2','explicit solver.scheme')
    launch(fixture('moving').replace('ghr_hll','entropy_llf'),'results-moving','homogeneous')
    launch(fixture('J2').replace('Ccfl: 0.4','Ccfl: 0.99'),'results-J2','Ccfl')
    launch(fixture('J2').replace('Ccfl: 0.4','Ccfl: 0.4\n  dt: 0.001'),'results-J2','stability limit')
def junctions():
    # Murillo & Garcia-Navarro 2V8 and 3V3. Directions in the published test
    # are away from the node. Convert the parent state to axial coordinates.
    for name,states in [('2V8',[(11.284,2.14,0.,-3.47,.010),(11.284,1.98,0.,3.39,.012)]),
                        ('3V3',[(27.,119.27,0.,0.,.5),(19.092,125.04,-100.,0.,1.),(19.092,125.04,-100.,0.,1.)])]:
        lines=['blood: {rho: 1000, mu: 0}','solver: {scheme: godunov_piecewise, Period: 0.0001, cycles: 1, Ccfl: 0.35}','network:']
        for j,(D,c0,p,fr,ratio) in enumerate(states):
            a0=math.pi*(D*.0005)**2
            artery=name=='2V8'
            K=1000*(.01*c0)**2/(.5 if artery else 11.5)
            c=math.sqrt(K/1000*(.5*math.sqrt(ratio) if artery else 10*ratio**10+1.5*ratio**(-1.5)))
            sn,tn=(1,2) if not j else (2,j+2)
            wall='E: 600000, hR: 0.1' if artery else 'vesselType: vein, K: 333.0'
            end='outletType: fixed' if j else 'inlet: fixed'
            lines.append(f' - {{label: v{j}, sn: {sn}, tn: {tn}, R0: 0.01, L: 0.1, M: 40, {wall}, {end}, shockInitial: {{A0: {a0}, beta: {K}, Pext: {p*133.322}, ratio: {ratio}, u: {fr*c*(1 if j else -1)}}}}}')
        s,y=launch('\n'.join(lines))
        print(name,'sonic incident supercritical',s['sonic'],s['incident'],s['supercritical'])
        check(s['incident']>0 and s['supercritical']>0 if name=='2V8' else s['sonic']>0,'transcritical JRS')
def tracer():
    text=fixture('bifurcation').replace('scheme: ghr_hll','scheme: dot, shockTracer: true')
    text=text.replace('inlet: Q','inlet: Q, inletPhi: 1.0').replace('0.025','0.04')
    s,y=launch(text,'results-bifurcation')
    check(s['max_tracer_error']<1e-18 and max(v['phi'] for v in y)>0.1,'scalar injection')
    check(all(0<=v['phi']<=1.000001 for v in y),'scalar bounds')
    uniform=text.replace('label:', 'shockInitial: {phi: 1.0}, backflowPhi: 1.0, label:')
    s,y=launch(uniform,'results-bifurcation')
    check(max(abs(v['phi']-1.) for v in y)<1e-8,'constant scalar')
    print('tracer residual',s['max_tracer_error'])
def hybrid_front():
    # The left J3 shock lies near 20 mm at 25 ms. Compare with the
    # independent two-material star state used by shock_reference.py.
    def overshoot(text):
        _, cells = launch(text, 'results-J3-hybrid')
        a0, star = .000099, .00018074580009349496
        local = [(row['A']-a0)/(star-a0) for row in cells if .010 < row['x'] < .030]
        check(len(local)==20 and min(local)<.01 and max(local)>.99, 'missing J3 wave')
        return max(0., max(local)-1., -min(local))
    case=fixture('J3-hybrid')
    original=overshoot(case.replace('hybrid_weno5','weno5'))
    hybrid=overshoot(case)
    print('J3 overshoot WENO5, hybrid',original,hybrid)
    check(hybrid<.002 and hybrid<.25*original,'J3 hybrid overshoot')
    launch(fixture('A2-muscl'),'results-A2-muscl')
    launch(fixture('A2-muscl').replace('characteristic','constant'),'results-A2-muscl','muscl_llf')
    launch(case.replace('M: 300','M: 4'),'results-J3-hybrid','M >= 5')
def pulse():
    # Same 0.03 Pa pulse and original tolerances as test_vein_wave_speed.
    text = """write_results: [P]
blood: {rho: 1050, mu: 0}
solver: {scheme: muscl_llf, Period: 0.25, cycles: 1, Ccfl: 0.4, OUTPUTNSTEP: 1}
network:
  - {label: vein, sn: 1, tn: 2, vesselType: vein, L: 0.1, M: 200, R0: 0.003, E: 300000,
     hR: 0.1, Pinit: 0, Pext: 0, gamma_profile: 2, inlet: P, inlet file: pressure.dat,
     outletType: reflection, RT: 0, outputIndex: [0.5]}
"""
    with tempfile.TemporaryDirectory() as work:
        root=Path(work)
        profile=''.join(f'{.001*j} {.03*math.sin(math.pi*j/100)**2}\n' for j in range(101))
        (root/'pressure.dat').write_text(profile+'0.25 0\n',encoding='ascii')
        peaks={}
        for scheme in ('entropy_llf','muscl_llf'):
            data=text.replace('muscl_llf',scheme)+'outputDir: '+scheme+'\n'
            (root/'in.yaml').write_text(data,encoding='ascii')
            r=subprocess.run([exe,'-i','in.yaml'],cwd=root,capture_output=True,text=True,
                             timeout=60,env=dict(os.environ,OMP_NUM_THREADS='1'))
            check(r.returncode==0,r.stderr)
            rows=(root/scheme/'vein_P.dat').read_text(encoding='ascii').splitlines()
            t,x,p=max((tuple(map(float,row.split())) for row in rows),key=lambda row:row[2])
            peaks[scheme]=(t,x,p)
            print('vein pulse',scheme,'peak (Pa), arrival (s)',p,t)
        t,x,p=peaks['muscl_llf']
        check(abs(p-.03)<.001 and abs(p-.03)<abs(peaks['entropy_llf'][2]-.03),'pulse peak')
        check(abs(t-.05-x/math.sqrt((100/3)*11.5/1050))<.002,'pulse arrival')
def smooth(space='weno5', entropy=False, cell=None):
    # Exact right simple wave, u=4(c-1), c_t+(5c-4)c_x=0, pre-breaking.
    # Quadrature of true cell means prevents point/average comparisons.
    a0=math.pi*.01**2
    def state(x,t):
        z=x
        for _ in range(22):
            d=.04*math.sin(2*math.pi*(z-.15))**8 if .15<z<.65 else 0.
            z=x-(1+5*d)*t
        a=a0*(1+d)**4
        return a,4*d*a
    def average(j,n,t):
        values=[state((j+.5+side*shift)/n,t) for shift in (.4305681557970263,.1699905217924281) for side in (-1,1)]
        return tuple(.1739274225687269*(a+b)+.3260725774312731*(c+d) for a,b,c,d in zip(*values))
    errors=[]
    for n in (50,100,200,400):
        lines=['blood: {rho: 1000, mu: 0}','solver: {scheme: godunov_piecewise, shockTime: ader3, shockSpace: weno5, Ccfl: 0.35, Period: 0.12, cycles: 1}','network:',
               ' - label: pulse','   sn: 1','   tn: 2','   R0: 0.01','   L: 1','   E: 15000','   hR: 0.1',f'   M: {n}','   inlet: fixed','   outletType: fixed','   shockRegions:']
        for j in range(n):
            a,q=average(j,n,0.)
            lines.append(f'    - {{from: {j}, A: {a}, Q: {q}}}')
        text='\n'.join(lines).replace('shockSpace: weno5','shockSpace: '+space)
        if entropy:
            text=text.replace('godunov_piecewise','entropy_fct').replace('ader3','ssprk2')
        if cell:
            text=text.replace('godunov_piecewise',cell)
            if cell=='cell_entropy_patch':
                text=text.replace('ader3','ssprk2')
        s,y=launch(text)
        errors.append(sum(abs(v['A']-average(j,n,.12)[0])for j,v in enumerate(y))/(n*a0))
    print(cell or ('entropy_fct' if entropy else 'ADER'), 'smooth errors',space,errors,'orders',[math.log2(a/b) for a,b in zip(errors,errors[1:])])
    if cell!='cell_entropy_patch':
        check(errors[-2]/errors[-1]>(3.2 if entropy else 5),'smooth convergence')
    return errors
if __name__=='__main__':
    steady()
    junctions()
    tracer()
    hybrid_front()
    pulse()
    original=smooth()
    hybrid=smooth('hybrid_weno5')
    check(hybrid[-1] <= 1.05*original[-1],'smooth wave accuracy')
