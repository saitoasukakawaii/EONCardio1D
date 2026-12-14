#!/usr/bin/env python3
"""Audit one-cycle native LTS against the preserved v11 synchronous 4 mm run.
No periodic convergence, formal order, grid closure or wall-clock claim.
"""
import argparse
import csv
import json
import math
import re
from pathlib import Path

import numpy as np

from audit_large_network import CASES, inventory, digest
from plan_grid_refinement import LEDGER, FIELDS, load_case, mesh_counts
from plan_cfl_budget import read_profile, estimate


def read_first(path, labels, period, full_count=None):
    with path.open(newline='') as f:
        header=next(csv.reader(f));x=np.loadtxt(f,delimiter=',',ndmin=2)
    if len(set(header))!=len(header) or tuple(header[:8])!=LEDGER or x.shape[1]!=len(header):
        raise ValueError('invalid or ambiguous CSV columns')
    if full_count is not None and len(x)!=full_count:
        raise ValueError('unexpected trajectory length')
    if len(x)<200 or not np.isfinite(x).all():
        raise ValueError('invalid waveform data')
    col={k:i for i,k in enumerate(header)};a=x[:200]
    names=[f'{k}_mid_{v}' for k in labels for v in FIELDS]
    if any(k not in col for k in names):raise ValueError('missing literal vessel label')
    if not np.array_equal(a[:,col['cycle']],np.ones(200)) or not np.allclose(a[:,col['phase']],np.arange(1,201)/200.,rtol=0,atol=1e-15) or not np.allclose(a[:,col['t']],np.arange(1,201)/200.*period,rtol=0,atol=1e-12):
        raise ValueError('first-cycle sampling mismatch')
    if np.any(a[:,col['volume_1d']]<=0) or any(np.any(a[:,col[k]]<=0) for k in names if k.endswith('_mid_area')):
        raise ValueError('invalid physical inventory')
    return {k:a[:,j] for k,j in col.items()}


def audit(previous,current,source,parallel=None):
    v11=json.loads((source/'validation/native-v11-large-audit.json').read_text());report={}
    for name,(rel,nv,nl,_,p0,lp) in CASES.items():
        cfg,vessels,labels,period=load_case(source/rel)
        ref=previous/f'{name}-004.csv';raw=current/f'{name}-lts.csv';log=current/f'{name}-lts.log'
        inlet=next(v for v in vessels if v.get('inlet')=='Q')
        if digest(ref)!=v11[name]['grid_4mm']['sha256'] or digest(source/rel)!=v11[name]['config_sha256'] or digest((source/rel).parent/inlet['inlet file'])!=v11[name]['inflow_sha256']:
            raise ValueError('reference receipt mismatch')
        a=read_first(raw,labels,period,200);b=read_first(ref,labels,period,200*v11[name]['grid_4mm']['cycles'])
        if set(a)!=set(b):raise ValueError('incompatible comparison columns')
        initial,cells=inventory(cfg,.004,p0,lp)
        balance=np.array([math.fsum([v,s,-initial,-i,d]) for v,s,i,d in zip(a['volume_1d'],a['storage_load'],a['net_in'],a['net_distal'])])
        err=float(np.max(np.abs(balance)))
        if err>1e-14 or np.max(abs(balance-a['mass_error']))>1e-14:
            raise ValueError('independent mass gate failed')
        lines=log.read_text();match=re.findall(r'^cycles=1 steps=(\d+) retries=(\d+) Newton_iterations=0 accepted_step_network_trials=(\d+) max_mass_drift_m3=([\d.eE+-]+) max_pressure_residual_pa=([\d.eE+-]+)$',lines,re.M)
        lts=re.findall(r'^local_time_factor=2 microticks=(\d+) cell_updates=(\d+) all_fast_updates=(\d+) max_local_mass_m3=([\d.eE+-]+)$',lines,re.M)
        if len(match)!=1 or len(lts)!=1 or (current/f'{name}-lts.exit').read_text().strip()!='0':raise ValueError('missing accepted LTS run receipt')
        steps,retries,trials=map(int,match[0][:3]);mass,pressure=map(float,match[0][3:]);ticks,work,fast=map(int,lts[0][:3]);local=float(lts[0][3])
        if steps<=0 or retries!=0 or trials!=steps or fast!=ticks*cells or not 0<work<fast or not 0<=mass<1e-14 or not 0<=pressure<1e-5 or not 0<=local<1e-16:
            raise ValueError('invalid LTS work or conservation receipt')
        worst={}
        for field in FIELDS:
            keys=[f'{v}_mid_{field}' for v in labels]
            errors={k:float(np.linalg.norm(a[k]-b[k])/max(np.linalg.norm(b[k]),1e-30)) for k in keys}
            key=max(errors,key=errors.get);worst[field]={'channel':key,'relative_l2':errors[key]}
        terminal=[k for k in a if k.startswith('load')]
        if len(terminal)!=2*nl:raise ValueError('unexpected terminal columns')
        errors={k:float(np.linalg.norm(a[k]-b[k])/max(np.linalg.norm(b[k]),1e-30)) for k in terminal}
        key=max(errors,key=errors.get);worst['terminal']={'channel':key,'relative_l2':errors[key]}
        counts=mesh_counts(vessels,.004);profile=read_profile(current/f'{name}-cfl.csv',counts)
        parallel_sha=None if parallel is None else digest(parallel/f'boileau-{name}-lts-smoke.csv')
        if parallel_sha is not None and parallel_sha!=digest(raw):raise ValueError('serial/OpenMP trajectory mismatch')
        report[name]={'parallel_raw_sha256':parallel_sha,'vessels':nv,'outlets':nl,'cells':cells,'period_s':period,'macro_steps':steps,'microticks':ticks,
                      'retries':retries,'cell_updates':work,'same_microgrid_all_fast_updates':fast,'work_ratio':work/fast,
                      'independent_sampled_mass_m3':err,'max_solver_mass_m3':mass,'max_local_mass_m3':local,
                      'max_terminal_pressure_residual_pa':pressure,'first_cycle_worst_relative_l2':worst,
                      'cfl_profile_estimate':estimate(counts,counts,profile),'raw_sha256':digest(raw),'log_sha256':digest(log),
                      'reference_sha256':digest(ref),'interpretation':'one-cycle comparison, changed temporal grid and forcing quadrature; work proxy, not timing'}
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('previous',type=Path);p.add_argument('current',type=Path)
    p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--parallel',type=Path);args=p.parse_args()
    print(json.dumps(audit(args.previous,args.current,args.source,args.parallel),indent=2,allow_nan=False))

if __name__=='__main__':main()
