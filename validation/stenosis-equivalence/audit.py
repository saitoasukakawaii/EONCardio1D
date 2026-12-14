#!/usr/bin/env python3
"""Independent SI audit of paired native/scalar stenosis face records."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

FIELDS = ('geometry severity q_target q_old dt perturb a_target b_target a_ref b_ref '
          'beta_up beta_down c0_up c0_down base_up base_down rho k1 k2 k3 '
          'a_hat b_hat q_hat r_hat native_q native_r native_a native_b native_history '
          'new_q new_up new_down new_a new_b new_head new_residual new_tangent '
          'new_diss new_storage new_be_defect').split()
EXPECTED = set(itertools.product((0, 1), (0., .5, .8), (-4e-6, -1e-6, 0., 1e-6, 4e-6),
                                 (-2e-6, 0., 2e-6), (2e-4, .01), (0, 1)))
KEY = FIELDS[:6]
FLOW_TOL, AREA_TOL = 2e-14, 1e-8


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(a, b, atol, rtol, message):
    require(math.isfinite(a) and math.isfinite(b) and abs(a-b) <= atol+rtol*abs(b), message)


def wall(r, side, area):
    require(area > 0., 'nonpositive area')
    ref = r['a_ref' if side == 'up' else 'b_ref']
    beta = r['beta_'+side]
    c = math.sqrt(beta*math.sqrt(area/ref)/(2*r['rho']))
    return r['base_'+side]+beta*(math.sqrt(area/ref)-1), c, 4*(c-r['c0_'+side])


def loss(r, q):
    return r['k1']*q + r['k2']*math.copysign(q*q,q) + r['k3']*(q-r['q_old'])/r['dt']


def check_case(r):
    require(all(math.isfinite(r[k]) for k in FIELDS), 'nonfinite record')
    key = tuple(r[k] for k in KEY)
    require(key in EXPECTED, 'unexpected case')
    geom, severity, target, old, dt, perturb = key
    close(r['rho'],1060.,0.,0.,'density')
    radius = .0025 if geom == 0 else .004
    close(r['a_ref'],math.pi*.003**2,0.,2e-12,'upstream reference area')
    close(r['b_ref'],math.pi*radius**2,0.,2e-12,'downstream reference area')
    close(r['beta_up'],700000*.0003/(.75*.003),0.,2e-12,'upstream stiffness')
    close(r['beta_down'],(900000 if geom == 0 else 500000)*.00025/(.75*radius),0.,2e-12,'downstream stiffness')
    a0 = r['a_ref']; a = (1-severity)*a0; ds = 2*math.sqrt(a/math.pi)
    k = (8*math.pi*.004*(.83*.006+1.64*ds)/(a*a),
         .76*1060*(1/a-1/a0)**2, 1.2*1060*.006/a0)
    for name, value in zip(('k1','k2','k3'), k):
        close(r[name],value,0.,2e-12,'coefficient '+name)
    close(r['a_target'],a0*(.92 if geom == 0 else 1.08),0.,2e-12,'target A')
    close(r['b_target'],r['b_ref']*(1.08 if geom == 0 else .92),0.,2e-12,'target B')
    close(r['a_hat'],r['a_target']*(.97 if perturb == 0 else 1.04),0.,2e-12,'predictor A')
    close(r['b_hat'],r['b_target']*(1.04 if perturb == 0 else .97),0.,2e-12,'predictor B')
    _,cu,iu = wall(r,'up',r['a_hat']); _,cd,idn = wall(r,'down',r['b_hat'])
    require(abs(r['q_hat']/r['a_hat'])<cu and abs(r['r_hat']/r['b_hat'])<cd,'supercritical predictor')
    wu = r['q_hat']/r['a_hat']+iu; wd = -r['r_hat']/r['b_hat']+idn
    def face_pair(a,b,q,s):
        p,cu,iu=wall(r,'up',a); pd,cd,idn=wall(r,'down',b)
        require(abs(q/a)<cu and abs(s/b)<cd,'supercritical root')
        close(q/a+iu,wu,1e-9,1e-10,'upstream invariant')
        close(-s/b+idn,wd,1e-9,1e-10,'downstream invariant')
        head=(p-pd)+.5*r['rho']*((q/a)**2-(s/b)**2)
        close(head,loss(r,q),2e-6,2e-10,'pressure-drop oracle')
        return head,cu,cd
    face_pair(r['a_target'],r['b_target'],target,target)
    require(r['native_history']==r['native_q'],'legacy publication/history mismatch')
    require(r['new_up']==r['new_q'] and r['new_down']==-r['new_q'],'candidate exact mass constraint')
    close(r['native_q'],r['native_r'],1e-14,0.,'native mass mismatch')
    for name in ('native_q','native_r','new_q'):
        close(r[name],target,FLOW_TOL,0.,'flow vs manufactured root')
    for side in ('a','b'):
        for solver in ('native','new'):
            close(r[solver+'_'+side],r[side+'_target'],0.,AREA_TOL,'area vs manufactured root')
        close(r['new_'+side],r['native_'+side],0.,AREA_TOL,'area equivalence')
    close(r['new_q'],r['native_q'],FLOW_TOL,0.,'flow equivalence')
    hn,_,_=face_pair(r['native_a'],r['native_b'],r['native_q'],r['native_r'])
    q=r['new_q']; h,cu,cd=face_pair(r['new_a'],r['new_b'],q,q)
    close(r['new_head'],h,2e-8,2e-12,'reported head')
    close(r['new_residual'],h-loss(r,q),2e-8,2e-12,'reported residual')
    tangent=-(r['rho']*(cu/r['new_a']+cd/r['new_b'])+r['k1']+2*r['k2']*abs(q)+r['k3']/dt)
    close(r['new_tangent'],tangent,0.,2e-12,'residual tangent')
    diss=dt*(r['k1']*q*q+r['k2']*abs(q)**3)
    storage=.5*r['k3']*(q*q-old*old); defect=.5*r['k3']*(q-old)**2
    require(r['new_diss']>=0. and r['new_be_defect']>=0.,'negative dissipation')
    for name,val in (('new_diss',diss),('new_storage',storage),('new_be_defect',defect)):
        close(r[name],val,1e-23,2e-12,'energy '+name)
    close(dt*q*h,diss+storage+defect,2e-18,2e-7,'discrete work balance')
    return dict(flow_difference=abs(q-r['native_q']), native_mass=abs(r['native_q']-r['native_r']),
                area_relative_difference=max(abs(r['new_'+s]/r['native_'+s]-1) for s in ('a','b')),
                native_head_error=abs(hn-loss(r,r['native_q'])), new_head_error=abs(h-loss(r,q)),
                work_error=abs(dt*q*h-diss-storage-defect))


def audit_rows(rows):
    seen=set(); maxima={}
    for r in rows:
        key=tuple(r[k] for k in KEY)
        require(key not in seen,'duplicate case')
        seen.add(key)
        try:
            errors=check_case(r)
        except ValueError as exc:
            raise ValueError(f'{key}: {exc}') from exc
        for name,error in errors.items():
            maxima[name]=max(maxima.get(name,0.),error)
    require(seen==EXPECTED,'missing or unexpected case')
    return {'status':'pass','scope':'local paired native node equivalence; not network time integration',
            'cases':len(seen),'maxima':maxima}


def audit(path):
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        require(reader.fieldnames==FIELDS,'unexpected columns')
        def records():
            for row in reader:
                require(None not in row and all(row[k] is not None for k in FIELDS),'malformed row')
                yield {k:float(row[k]) for k in FIELDS}
        report=audit_rows(records())
    report['receipt_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    return report


def exact_fixture(key):
    # Synthetic algebraic receipt used only to exercise the Python auditor.
    # It is not output of either C++ solver.
    g,s,q,old,dt,pert=key
    radius=.0025 if g==0 else .004; a0=math.pi*.003**2; b0=math.pi*radius**2
    bu=700000*.0003/(.75*.003); bd=(900000 if g==0 else 500000)*.00025/(.75*radius)
    a=a0*(.92 if g==0 else 1.08); b=b0*(1.08 if g==0 else .92)
    ai=a*(.97 if pert==0 else 1.04); bi=b*(1.04 if pert==0 else .97)
    ast=(1-s)*a0; ds=2*math.sqrt(ast/math.pi)
    r=dict(zip(KEY,key));r.update(a_target=a,b_target=b,a_ref=a0,b_ref=b0,beta_up=bu,beta_down=bd,
        c0_up=math.sqrt(bu/(2*1060)),c0_down=math.sqrt(bd/(2*1060)),base_up=0.,base_down=8000.,rho=1060.,
        k1=8*math.pi*.004*(.83*.006+1.64*ds)/(ast*ast),k2=.76*1060*(1/ast-1/a0)**2,k3=1.2*1060*.006/a0,
        a_hat=ai,b_hat=bi)
    p,cu,iu=wall(r,'up',a);pd,cd,idn=wall(r,'down',b)
    _,_,iuh=wall(r,'up',ai);_,_,idh=wall(r,'down',bi)
    r['q_hat']=ai*(q/a+iu-iuh);r['r_hat']=bi*(q/b-idn+idh)
    drop=loss(r,q);r['base_up']=drop-((p-pd)+.5*1060*((q/a)**2-(q/b)**2))
    r.update(native_q=q,native_r=q,native_a=a,native_b=b,native_history=q,new_q=q,new_up=q,new_down=-q,
             new_a=a,new_b=b,new_head=drop,new_residual=0.,
             new_tangent=-(1060*(cu/a+cd/b)+r['k1']+2*r['k2']*abs(q)+r['k3']/dt),
             new_diss=dt*(r['k1']*q*q+r['k2']*abs(q)**3),new_storage=.5*r['k3']*(q*q-old*old),
             new_be_defect=.5*r['k3']*(q-old)**2)
    return r


def self_test():
    rows=[exact_fixture(k) for k in sorted(EXPECTED)]
    require(audit_rows(rows)['cases']==360,'valid fixture rejected')
    valid=exact_fixture((0,.8,4e-6,-2e-6,2e-4,0))
    mutations=[('new_down',valid['new_q']),('native_history',0.),('native_a',0.),
               ('new_tangent',-1.),('new_be_defect',-1.),('k2',0.),('q_hat',0.),('new_head',float('nan'))]
    bad_cases=[]
    for field,value in mutations:
        bad=dict(valid);bad[field]=value;bad_cases.append([bad if tuple(x[k] for k in KEY)==tuple(valid[k] for k in KEY) else x for x in rows])
    bad_cases.extend([rows[:-1],rows+[rows[0]]])
    for bad in bad_cases:
        try:
            audit_rows(bad)
        except ValueError:
            continue
        raise AssertionError('invalid receipt accepted')
    print('auditor self-test: 360 algebraic fixtures, 10 corrupted/missing/duplicate receipts rejected')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path,nargs='?');p.add_argument('report',type=Path,nargs='?')
    p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test:self_test()
    else:
        require(a.receipt is not None and a.report is not None,'receipt and report required')
        report=audit(a.receipt);a.report.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
