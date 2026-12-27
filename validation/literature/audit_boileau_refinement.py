#!/usr/bin/env python3
"""Require separate fixed-input three-grid checks; no paper-gate substitution."""
import argparse,json,pathlib
import numpy as np
from prepare_boileau import sha
from spatial_metrics import compare_spatial

def refinement(root,b):
    out=[]
    if b==1:
        for mu in ('0','0.004'):
            data=[np.genfromtxt(root/f'pulse-{mu}-{n}.csv',names=True,delimiter=',') for n in (1000,2000,4000)]
            for i in (0,1):
                for t in (.1,.3,.5,.7,.9,1.1,1.3,1.5):
                    a,c=[d[np.isclose(d['t'],t,atol=1e-12,rtol=0)] for d in data[i:i+2]]
                    m=compare_spatial(c['x'],c['pressure_pa'],a['x'],a['pressure_pa'],.05,9.95)
                    out.append({'mu':mu,'pair':[1000*2**i,2000*2**i],'time':t,'relative_l2':m['relative_l2']})
        # Spatial shape of a narrow pulse is more sensitive than a cardiac-cycle
        # mean pressure. Explicit separate 5% profile gate, not a cardiac gate.
        fine=[x['relative_l2'] for x in out if x['pair'][0]==2000];limit=.05
    else:
        import yaml
        from boileau_ends import read_ends, signals
        ds=[];end_series=[];fixed=None
        for tag in ('004','002','001'):
            directory=root/f'native-{tag}'
            p=directory/'waveforms.csv'
            spec=yaml.safe_load((directory/'case.yaml').read_text())
            network=yaml.safe_load((directory/'network.yaml').read_text())
            settings=(spec,network['blood'],network['solver'],
                      [{k:v for k,v in item.items() if k!='M'} for item in network['network']],
                      sha((directory/'inflow.dat').read_bytes()))
            if fixed is not None and fixed!=settings:raise ValueError('non-mesh inputs differ')
            fixed=settings
            for v in network['network']:
                if v['M']!=max(4,int(np.ceil(v['L']/float('0.'+tag)))):
                    raise ValueError('mesh does not match registered resolution')
            a=np.genfromtxt(p,names=True,delimiter=',',deletechars='')
            mask=a['cycle']==spec['cycles']
            last=a[mask]
            if spec.get('observe_vessel_ends',False):
                ends,_=read_ends(directory,b,network,spec,a)
                end_series.append(signals(b,ends[mask]))
            if len(last)<2 or not all(np.isfinite(last[k]).all() for k in last.dtype.names):raise ValueError('invalid native cycle')
            ds.append(last)
        fields=[k for k in ds[0].dtype.names if k.endswith(('_P','_Q','_A'))]
        if not fields or any([k for k in x.dtype.names if k.endswith(('_P','_Q','_A'))]!=fields for x in ds):
            raise ValueError('different refinement field identities')
        for i in (0,1):
            a,c=ds[i:i+2]
            if a.shape!=c.shape or not np.array_equal(a['phase_s'],c['phase_s']):raise ValueError('phase mismatch')
            for k in fields:
                floor={'P':1.,'Q':1e-10,'A':1e-10}[k[-1]]
                e=float(np.linalg.norm(a[k]-c[k])/max(np.linalg.norm(c[k]),floor*np.sqrt(len(c))))
                out.append({'pair':['004','002'] if i==0 else ['002','001'],'channel':k,'relative_l2':e})
            if end_series:
                for k,coarse in end_series[i].items():
                    fine_values=end_series[i+1][k]
                    floor=1.e-10 if k.endswith(('_Q','_A')) else 1.
                    e=float(np.linalg.norm(coarse-fine_values)/max(np.linalg.norm(fine_values),
                                                                   floor*np.sqrt(len(fine_values))))
                    out.append({'pair':['004','002'] if i==0 else ['002','001'],'channel':k,'relative_l2':e})
        fine=[x['relative_l2'] for x in out if x['pair'][0]=='002'];limit=.01
    if not fine or not all(x is not None and np.isfinite(x) for x in fine):raise ValueError('invalid fine-grid error')
    return {'benchmark':b,'scope':'three-grid native comparison; CFL changes with mesh, not formal order','fine_limit':limit,'worst_fine':max(fine),'comparisons':out,'pass':max(fine)<=limit}

def main(root,b):
    report=refinement(root,b)
    (root/'refinement.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2,allow_nan=False));return 0 if report['pass'] else 1
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=pathlib.Path);p.add_argument('benchmark',type=int,choices=range(1,7));a=p.parse_args();raise SystemExit(main(a.directory,a.benchmark))
