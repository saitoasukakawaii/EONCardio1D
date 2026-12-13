#!/usr/bin/env python3
"""Audit supplied large-network runs; retain failed gates as evidence, not successes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import yaml

CASES = {
    'matthys': ('input/matthys2007/Matthys2007.yaml', 37, 16, 12, 0., 0.),
    'adan': ('input/adan56/adan56.yaml', 77, 31, 10, 10000., 10000.),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(cfg, dx, pressure, load_pressure, mesh_plan=None):
    sigma = float(cfg['blood'].get('sigma', .5))
    values = []
    cells = 0
    mesh_plan = {} if mesh_plan is None else mesh_plan.copy()
    for v in cfg['network']:
        length = float(v['L'])
        n = max(4, math.ceil(length/dx))
        count = mesh_plan.pop(v['label'], n)
        if type(count) is not int or count < n or count > 100000:
            raise ValueError('invalid mesh count: ' + v['label'])
        n = count
        cells += n
        rp = float(v['R0'] if 'R0' in v else v['Rp'])
        rd = rp if 'R0' in v else float(v['Rd'])
        for j in range(n):
            r = rp + (rd-rp)*(j+.5)/n
            h = float(v['h0']) if 'h0' in v else float(v['hR'])*r if 'hR' in v else r*(.2802*math.exp(-505.3*r)+.1324*math.exp(-11.14*r))
            beta = float(v['E'])*h/((1-sigma*sigma)*r)
            ratio = 1+(pressure-float(v.get('Pext',0))-float(v.get('Pd',0)))/beta
            if ratio <= 0:
                raise ValueError('nonpositive initial radius ratio')
            values.append(math.pi*r*r*ratio*ratio*length/n)
        if v.get('outletType') == 'wk3':
            values.append(float(v['Cc'])*load_pressure)
    if mesh_plan:
        raise ValueError("unknown vessels in mesh plan")
    return math.fsum(values), cells


def audit(path, cfg, dx, period, cycles, pressure, load_pressure, strict, mesh_plan=None):
    x = np.genfromtxt(path, delimiter=',', names=True)
    if len(x) != cycles*200:
        raise ValueError(f'{path}: incomplete cycle records')
    if any(not np.isfinite(x[n]).all() for n in x.dtype.names):
        raise ValueError(f'{path}: nonfinite record')
    beat = np.repeat(np.arange(1,cycles+1),200)
    phase = np.tile(np.arange(1,201)/200.,cycles)
    if not np.array_equal(beat,x['cycle']) or not np.allclose(x['phase'],phase,rtol=0,atol=1e-15) or not np.allclose(x['t'],(beat-1+phase)*period,rtol=0,atol=1e-12):
        raise ValueError('cycle/time mismatch')
    if np.any(x['volume_1d'] <= 0) or any(np.any(x[n] <= 0) for n in x.dtype.names if n.endswith('_mid_area')):
        raise ValueError('nonpositive area or inventory')
    initial,cells = inventory(cfg,dx,pressure,load_pressure,mesh_plan)
    balance = np.array([math.fsum([r['volume_1d'],r['storage_load'],-initial,-r['net_in'],r['net_distal']]) for r in x])
    if np.max(abs(balance-x['mass_error'])) > 1e-14:
        raise ValueError('independent ledger disagrees with exported ledger')
    error = float(np.max(abs(balance)))
    names = [n for n in x.dtype.names if '_mid_' in n or n.startswith('load')]
    if cycles > 1:
        channel = {n: float(np.max(abs(x[n][-200:]-x[n][-400:-200]))/max(np.max(abs(x[n][-200:])),1e-30)) for n in names}
        worst = max(channel,key=channel.get)
        convergence = {'max_relative_linf':channel[worst], 'channel':worst, 'pass':channel[worst]<1e-3}
    else:
        convergence = None
    return x, {'sha256':digest(path),'cycles':cycles,'cells':cells,'initial_inventory_m3':initial,
               'max_sampled_balance_m3':error,'first_cycle_sampled_balance_m3':float(np.max(abs(balance[:200]))),
               'mass_gate_m3':1e-14 if strict else 1e-12,'mass_pass':error <= (1e-14 if strict else 1e-12),
               'periodic_gate':convergence}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1])
    args=p.parse_args(); report={}
    for name,(rel,vessels,outlets,cycles,pressure,load_pressure) in CASES.items():
        config=args.source/rel; cfg=yaml.safe_load(config.read_text())
        source=next(v for v in cfg['network'] if v.get('inlet')=='Q')
        inlet=config.parent/source['inlet file']; period=float(np.loadtxt(inlet)[-1,0])
        if len(cfg['network'])!=vessels or sum('outletType' in v for v in cfg['network'])!=outlets:
            raise ValueError('unexpected supplied topology')
        a,ar=audit(args.directory/f'{name}-008.csv',cfg,.008,period,cycles,pressure,load_pressure,False)
        b,br=audit(args.directory/f'{name}-004.csv',cfg,.004,period,cycles,pressure,load_pressure,False)
        _,sr=audit(args.directory/f'{name}-strict-004.csv',cfg,.004,period,1,pressure,load_pressure,True)
        if not sr['mass_pass']:
            raise ValueError('strict first-cycle regression failed')
        grid={n:float(np.linalg.norm(a[n][-200:]-b[n][-200:])/max(np.linalg.norm(b[n][-200:]),1e-30)) for n in b.dtype.names if '_mid_' in n or n.startswith('load')}
        worst=max(grid,key=grid.get)
        report[name]={'config_sha256':digest(config),'inflow_sha256':digest(inlet),'vessels':vessels,'outlets':outlets,
            'coarse':ar,'fine':br,'strict_fine_first_cycle':sr,
            'legacy_grid_gate':{'max_relative_l2':grid[worst],'channel':worst,'pass':grid[worst]<.01},
            'literature_reproduction':'not established'}
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
