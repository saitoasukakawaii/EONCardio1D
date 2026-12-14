#!/usr/bin/env python3
"""Independent SI-unit audit of the native two-vessel stenosis receipt."""
import argparse
import csv
import json
import math
from pathlib import Path

RHO, R, MU, LS = 1060., .003, .004, .006
A0 = math.pi * R**2
BETA = 700000. * .0003 / ((1-.5**2)*R)
EXPECTED = {(12, .8, 1), (12, .5, 0), (12, .8, 0), (24, .5, 0), (24, .8, 0)}
FIELDS = 'cells severity rest step t0 t1 dt cfl_limit inlet_pa q_history_before q_history_after q_up q_down a_up a_down p_up p_down q_in q_out v_up_before v_up_after v_down_before v_down_after k1 k2 k3 min_area'.split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def coefficients(severity):
    a = (1-severity)*A0
    ds = 2*math.sqrt(a/math.pi)
    return (32*(.83*LS+1.64*ds)/a*MU*math.pi/(4*a),
            (A0/a-1)**2*1.52*RHO/(2*A0**2), 1.2*RHO*LS/A0)


def check_row(x, prev):
    require(all(math.isfinite(x[k]) for k in FIELDS), 'nonfinite record')
    h, q, qd = x['dt'], x['q_up'], x['q_down']
    require(h > 0 and h <= .2*x['cfl_limit']*(1+1e-12), 'CFL bound')
    require(abs(x['t1']-x['t0']-h)<2e-15, 'time increment')
    if prev is None:
        require(x['step']==0 and x['t0']==0 and x['q_history_before']==0, 'initial history')
    else:
        require(x['step']==prev['step']+1 and x['t0']==prev['t1'], 'discontinuous step sequence')
        require(x['q_history_before']==prev['q_history_after'], 'discontinuous inertial history')
        for side in ('up','down'):
            require(x[f'v_{side}_before']==prev[f'v_{side}_after'], 'discontinuous volume')
    require(abs(q-qd)<1e-14 and q==x['q_history_after'], 'interface mass/history')
    require(min(x['a_up'],x['a_down'],x['min_area'])>0, 'nonpositive area')
    k1,k2,k3=coefficients(x['severity'])
    for k,v in zip(('k1','k2','k3'),(k1,k2,k3)):
        require(math.isclose(x[k],v,rel_tol=2e-12), 'coefficient mismatch '+k)
    for side in ('up','down'):
        require(abs(x[f'p_{side}']-BETA*(math.sqrt(x[f'a_{side}']/A0)-1))<2e-6,'wall pressure mismatch')
    head=x['p_up']-x['p_down']+.5*RHO*((q/x['a_up'])**2-(qd/x['a_down'])**2)
    dissipative=k1*q+k2*q*abs(q)
    expected=dissipative+k3*(q-x['q_history_before'])/h
    error=abs(head-expected)
    require(error<2e-6+2e-10*abs(expected), 'stenosis pressure-drop mismatch')
    require(q*dissipative>=0, 'negative dissipation')
    masses=[abs(x['v_up_after']-x['v_up_before']-h*(x['q_in']-q)),
            abs(x['v_down_after']-x['v_down_before']-h*(qd-x['q_out']))]
    require(max(masses)<2e-17,'per-vessel mass imbalance')
    inlet=0. if x['rest'] else 400*math.sin(2*math.pi*(x['t0']+.5*h)/.2)
    require(abs(x['inlet_pa']-inlet)<1e-9,'inlet waveform mismatch')
    if x['rest']:
        require(max(abs(q),abs(qd),abs(x['q_in']),abs(x['q_out']))<1e-13,'rest flow drift')
    return error,max(masses),q*dissipative*h


def audit(path):
    groups={}
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        require(reader.fieldnames==FIELDS,'unexpected receipt columns')
        for row in reader:
            require(None not in row and all(row[k] is not None for k in FIELDS),'malformed receipt')
            x={k:float(row[k]) for k in FIELDS}
            key=(x['cells'],x['severity'],x['rest'])
            require(key in EXPECTED,'unexpected case')
            groups.setdefault(key,[]).append(x)
    require(set(groups)==EXPECTED,'missing case')
    result={}
    for key,rows in groups.items():
        prev=None; errors=[]; masses=[]; energies=[]; transfer=[]
        for x in rows:
            e,m,w=check_row(x,prev)
            errors.append(e);masses.append(m);energies.append(w)
            transfer.append(x['dt']*(x['q_in']-x['q_out']));prev=x
        require(abs(rows[-1]['t1']-(.01 if key[2] else .4))<2e-15,'incomplete case')
        q=[x['q_up'] for x in rows]
        if not key[2]:
            require(min(q)<-1e-8 and max(q)>1e-8,'missing forward/reverse flow')
            require(math.fsum(energies)>0 and max(abs(coefficients(key[1])[1]*v*abs(v)) for v in q)>.01,'quadratic term not exercised')
        total=sum(rows[-1][f'v_{s}_after']-rows[0][f'v_{s}_before'] for s in ('up','down'))
        imbalance=abs(total-math.fsum(transfer))
        require(imbalance<2e-15,'cumulative mass imbalance')
        result[str(key)]={'steps':len(rows),'max_head_error_pa':max(errors),'max_step_mass_error_m3':max(masses),
                          'cumulative_mass_error_m3':imbalance,'min_q_m3_s':min(q),'max_q_m3_s':max(q),
                          'dissipative_work_j':math.fsum(energies)}
    return {'status':'pass','scope':'manufactured native 1D network, not literature/clinical validation','cases':result}


def self_test():
    q=2e-6;h=1e-4;k1,k2,k3=coefficients(.8);loss=k1*q+k2*q*abs(q)+k3*q/h
    # Independent algebraic receipt, not a simulated trajectory.
    a=A0;ap=A0*(1+loss/BETA)**2
    p=BETA*(math.sqrt(ap/A0)-1)
    # Make flow areas equal by using the pressure oracle at q=0 for rest,
    # then exercise signed loss with the kinetic head term via bisection.
    lo,hi=A0,ap*1.1
    for _ in range(100):
        mid=(lo+hi)/2
        head=BETA*(math.sqrt(mid/A0)-1)+.5*RHO*((q/mid)**2-(q/a)**2)
        if head<loss:lo=mid
        else:hi=mid
    ap=(lo+hi)/2;p=BETA*(math.sqrt(ap/A0)-1)
    x=dict(zip(FIELDS,[12,.8,0,0,0,h,h,5*h,400*math.sin(2*math.pi*.5*h/.2),0,q,q,q,ap,a,p,0,q,q,
                       1e-6,1e-6,1e-6,1e-6,k1,k2,k3,a]))
    check_row(x,None)
    for field,value in [('p_up',p-1.),('q_down',q*1.1),('v_up_after',1.1e-6),('q_history_before',q),('k2',k1),('a_up',float('nan'))]:
        bad=dict(x);bad[field]=value
        try:check_row(bad,None)
        except ValueError:continue
        raise AssertionError('mutation accepted: '+field)
    print('independent receipt oracle: valid record and six rejected mutations')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path,nargs='?');p.add_argument('report',type=Path,nargs='?');p.add_argument('--self-test',action='store_true')
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        require(a.receipt is not None and a.report is not None,'receipt and report required')
        report=audit(a.receipt);a.report.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
