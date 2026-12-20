"""Full CLI verification, including independent self-similar cell averages."""
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import csv,sys,subprocess,os
import numpy as np
import pandas as pd
import yaml
from shock_reference import cases,run
methods={
    'godunov2':('godunov_piecewise','characteristic','ssprk2'),
    'ghr':('ghr_hll','characteristic','ssprk2'),
    'dot':('dot','characteristic','ssprk2'),
    'weno5':('godunov_piecewise','weno5','ssprk2'),
    'ader3':('godunov_piecewise','weno5','ader3'),
    'entropy':('entropy_llf','constant','ssprk2'),
    'hybrid2':('godunov_piecewise','hybrid_weno5','ssprk2'),
    'hybrid3':('godunov_piecewise','hybrid_weno5','ader3'),
    'muscl':('muscl_llf','characteristic','ssprk2'),
    'fct':('entropy_fct','weno5','ssprk2'),
    'network':('network_entropy','weno5','ssprk2'),
    'local':('cell_entropy','hybrid_weno5','ssprk2'),
    'patch':('cell_entropy_patch','hybrid_weno5','ssprk2')}
extended_methods={'hybrid2','hybrid3','muscl'}
def case(name,n,method):
    length,gate,end,ml,mr,l,r=cases[name]
    dx=length/n
    scheme,space,order=methods[method]
    total=n+(n//2 if name=='J3' else 0)
    vessel=dict(label='tube',sn=1,tn=2,L=dx*total,M=total,R0=.01,inlet='fixed',outletType='fixed')
    if ml[4]==10:vessel.update(vesselType='vein',K=ml[1])
    else:vessel.update(E=500000.,hR=.1)
    vessel['shockRegions']=[dict(**{'from':j},A0=float(k[0]),beta=float(k[1]),Pext=float(k[2]),A=float(b[0]),u=float(b[1]))
        for j,k,b in [(0,ml,l),(round(gate/dx),mr,r)]]
    return dict(blood=dict(rho=ml[3],mu=0.),network=[vessel],
        solver=dict(scheme=scheme,shockSpace=space,shockTime=order,Period=end,cycles=1,Ccfl=.4),write_results=[])
def launch(exe,cfg):
    with TemporaryDirectory() as d:
        root=Path(d)
        (root/'run.yaml').write_text(yaml.safe_dump(cfg,sort_keys=False),encoding='utf8')
        job=subprocess.run([exe,'-i','run.yaml'],cwd=root,text=True,capture_output=True,timeout=200,
                           env={**os.environ,'OMP_NUM_THREADS':'1'})
        if job.returncode:raise RuntimeError(job.stderr+job.stdout[-250:])
        with open(root/'results/shock_summary.csv') as f:info={k:float(v)for k,v in next(csv.DictReader(f)).items()}
        if cfg['solver']['scheme'] in ('entropy_fct','network_entropy'):
            with open(root/'results/shock_advanced.csv') as f:
                audit={k:float(v) for k,v in next(csv.DictReader(f)).items()}
            assert 0<=audit['min_theta']<=1 and audit['max_entropy_defect']<1.e-12, audit
            if cfg['solver']['scheme']=='network_entropy':
                assert audit['max_network_defect_J']<1.e-10, audit
        if cfg['solver']['scheme'] in ('cell_entropy','cell_entropy_patch'):
            with open(root/'results/cell_summary.csv') as f:
                audit={k:float(v) for k,v in next(csv.DictReader(f)).items()}
            assert audit['max_defect_J'] < 1.e-10 and 0<=audit['min_theta']<=1, audit
            assert audit['checks']==info['steps']*sum(v['M'] for v in cfg['network'])
        cells=pd.read_csv(root/'results/shock_cells.csv',converters={'A':float,'Q':float})
        if not np.all(np.isfinite(cells)) or not info['min_A']>0:raise ValueError(info)
        return info,cells
def one(arg):
    exe,name,n,m=arg
    try:
        cfg=case(name,n,m)
        info,c=launch(exe,cfg)
        c=c.iloc[:n].copy()
        assert len(c)==n and info['time']==cases[name][2]
        c['case']=name;c['N']=n;c['method']=m;c['CFL']=.4
        summary={'case':name,'N':n,'method':m,'CFL':.4,'status':'ok',**info,
                 'vol_residual':info['max_mass_error']/info['volume0']}
        return summary,c[['case','N','method','CFL','j','A','Q']]
    except Exception as error:
        print('FAILED',name,n,m,str(error),flush=True)
        return None
def benchmark(exe,prefix,levels,extended=False,advanced=False,network=False,local=False,patch=False):
    local = local or patch
    network = network or local
    advanced = advanced or network
    extended = extended or advanced
    jobs=[(str(Path(exe).resolve()),c,n,m)for c in cases for n in levels for m in methods
          if (extended or m not in extended_methods)
          and (advanced or m!='fct')
          and (network or m!='network')
          and (local or m!='local')
          and (patch or m!='patch')
          and (m not in ('entropy','muscl','fct') or cases[c][3]==cases[c][4])]
    with ThreadPoolExecutor(4) as pool:res=list(pool.map(one,jobs))
    good=[x for x in res if x is not None]
    print('completed',len(good),'of',len(jobs),flush=True)
    pd.DataFrame(x[0] for x in good).to_csv(prefix+'_runs.csv',index=False)
    pd.concat([x[1] for x in good]).to_csv(prefix+'_cells.csv',index=False)
    assert len(good)==len(jobs)
    run(prefix)
    df=pd.read_csv(prefix+'_metrics.csv')
    assert max(df.vol_residual)<1e-10 and min(df.min_A)>0
    assert np.isfinite(df.A_rel_L1).all()
    assert max(df[df.case=='WB'].final_max_abs_Q)<1e-12
    if extended:
        j3=df[df.case=='J3'].pivot(index='N',columns='method',values='left_overshoot')
        assert (j3.hybrid3 < j3.ader3).all(),j3
        assert (j3.hybrid2 < j3.weno5).all(),j3
        if local:
            assert (j3.local < j3.network).all(),j3
    for (m,c),g in df.groupby(['method','case']):
        if c in ('WB','T1early'):continue
        a=g.sort_values('N').A_rel_L1.to_numpy()
        assert a[-1]<a[0] and a[-1]<.04,(m,c,a)
    print(df[df.N==max(levels)].pivot(index='case',columns='method',values='A_rel_L1').to_string())
if __name__=='__main__':
    benchmark(sys.argv[1],sys.argv[2],(100,200,400) if '--full' in sys.argv else (40,80,160),
              extended='--extended' in sys.argv,advanced='--advanced' in sys.argv,network='--network' in sys.argv,
              local='--local' in sys.argv,patch='--patch' in sys.argv)
