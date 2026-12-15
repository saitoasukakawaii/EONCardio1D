"""Single- or paired-tree comparison. Run from any directory with a Release eon-micro."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
from time import perf_counter
import numpy as np
import yaml

ROOT=Path(__file__).resolve().parents[1]
ORDERS=(4,8,12,16)


def generate(exe,out,repeats,tree):
    times={n:[] for n in ORDERS}
    rng=random.Random(718)
    for i in range(repeats):
        for n in rng.sample(ORDERS,len(ORDERS)):
            y=out/f'wk{n}.yaml'
            start=perf_counter()
            subprocess.run([sys.executable,str(ROOT/'scripts/fit_multiwk.py'),str(tree),
                            str(y),'--exe',str(exe),'--sections',str(n),
                            '--starts','3','--iterations','500','--bins','1000','--fmax','50'],
                           check=True,stdout=subprocess.DEVNULL)
            times[n].append(perf_counter()-start)
            print('fit',i,n,round(times[n][-1],3),flush=True)
    return times


def run(exe,out,cycles,repeats,tree,paired):
    paths={}
    template=yaml.safe_load(tree.read_text(encoding='utf8'))
    for n in (0,*ORDERS):
        cfg=yaml.safe_load((out/f'wk{n}.yaml' if n else tree).read_text(encoding='utf8'))
        m=cfg['microcirculation']
        bed=m['beds'][0]
        if n:
            assert len(bed['sections'])==n
            for key in (('artery','vein','Pa0','Pv0') if paired else ('artery','Pa0','Pout')):
                assert bed[key]==template['microcirculation']['beds'][0][key]
            m['beds']=template['microcirculation']['beds']
            assert cfg==template
            m['beds']=[bed]
        m['steps']*=cycles
        path=out/f'case{n}_{cycles}.yaml'
        path.write_text(yaml.safe_dump(cfg,sort_keys=False),encoding='utf8')
        paths[n]=path
    rng=random.Random(211+cycles)
    rows=[]
    hashes={}
    for i in range(repeats+1):
        for n in rng.sample(list(paths),len(paths)):
            trace=out/f'trace{n}_{cycles}.csv'
            start=perf_counter()
            proc=subprocess.run([str(exe),str(paths[n]),str(trace),'--benchmark'],
                                stdout=subprocess.PIPE,check=True)
            wall=perf_counter()-start
            init,solve=map(float,proc.stdout.split(b'EON_SECONDS ')[-1].split()[:2])
            digest=hashlib.sha256(trace.read_bytes()).hexdigest()
            if hashes.setdefault(n,digest)!=digest:
                raise RuntimeError('non-reproducible trace')
            if i:
                rows.append(dict(cycles=cycles,order=n,repeat=i,init=init,solve=solve,
                                 total=init+solve,wall=wall))
        print('cycles',cycles,'round',i,flush=True)
    return rows


def errors(out,cycles,paired):
    size=2000 if paired else 2500
    def trace(n):
        t=np.loadtxt(out/f'trace{n}_{cycles}.csv',skiprows=1,delimiter=',')
        assert np.isfinite(t).all() and len(t)==size*cycles
        assert np.max(abs(t[:,2]))<1.e-14
        if paired:
            np.testing.assert_allclose(t[:,4],-t[:,-1],atol=1.e-18)
        return t
    a=trace(0)
    result={}
    for n in ORDERS:
        b=trace(n)
        np.testing.assert_array_equal(a[:,0],b[:,0])
        result[n]={}
        if paired:
            dv=1.e9*.0004*np.cumsum((b[:,6]+b[:,8])-(a[:,6]+a[:,8]))
            result[n]['peak_storage_difference_uL']=float(np.max(abs(dv)))
        for period in range(cycles+1):
            window=slice(size*(period-1),size*period) if period else slice(None)
            metrics={}
            for j,name in enumerate(('Pa','Qa','Pv','Qv') if paired else ('Pa','Qa'),start=5):
                scale=1. if j%2 else 1e6
                ref=a[window,j]*scale
                e=b[window,j]*scale-ref
                rms=np.sqrt(np.mean(e**2))
                metrics[name]=dict(rms=float(rms),peak=float(np.max(abs(e))),
                                   relative=float(np.linalg.norm(e)/np.linalg.norm(ref)),
                                   rms_over_range=float(rms/np.ptp(ref)))
            result[n][f'cycle{period}' if period else 'all']=metrics
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--fit-repeats',type=int,default=3)
    p.add_argument('--repeats',type=int,default=7)
    p.add_argument('--single',action='store_true',help='Use single-ended Olufsen tree, use a separate output directory')
    args=p.parse_args()
    tree=ROOT/'examples'/('singleTree.yaml' if args.single else 'pairedTree.yaml')
    if min(args.fit_repeats,args.repeats)<1:
        p.error('positive repetition counts required')
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    exe=args.exe.resolve()
    def save(name,obj):
        (out/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8')
    fits=generate(exe,out,args.fit_repeats,tree)
    stats={n:yaml.safe_load((out/f'wk{n}.metrics.yaml').read_text())[0] for n in ORDERS}
    save('fits.json',dict(seconds=fits,metrics=stats))
    rows=[]
    for cycles in (1,3):
        rows.extend(run(exe,out,cycles,args.repeats,tree,not args.single))
        save('timings.json',rows)
        save(f'errors{cycles}.json',errors(out,cycles,not args.single))


if __name__=='__main__':
    main()
