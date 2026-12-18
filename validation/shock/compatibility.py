"""Compare legacy text outputs against a reference binary on three one-cycle inputs.
Usage: python compatibility.py original.exe new.exe solver-source-root
Requires PyYAML. The inputs in the checkout are never edited.
"""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import yaml

baseline, candidate, root = [Path(arg).resolve() for arg in sys.argv[1:]]
def run(exe, name, method=None):
    src=root/'input'/name
    cfg=yaml.safe_load((src/(name+'.yaml')).read_text(encoding='utf-8'))
    cfg['solver']['cycles']=1
    if method:
        cfg['solver'].update(scheme=method, Ccfl=0.4)
    cfg['outputDir']='out'
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        for v in cfg['network']:
            if 'inlet file' in v:
                shutil.copy(src/v['inlet file'], p)
        (p/'case.yaml').write_text(yaml.safe_dump(cfg,sort_keys=False),encoding='utf-8')
        proc=subprocess.run([exe,'-i','case.yaml'],env={**os.environ,'OMP_NUM_THREADS':'1'},cwd=p,capture_output=True,text=True,timeout=240)
        if proc.returncode:
            raise RuntimeError((proc.stderr+proc.stdout)[-500:])
        if method:
            with open(p/'out/shock_summary.csv') as f:
                row=next(csv.DictReader(f))
                assert float(row['min_A'])>0
                return (row['steps'],row['retries'],row['low_order_steps'],float(row['max_mass_error'])/float(row['volume0']))
        result={f.name:f.read_bytes() for f in (p/'out').glob('*.dat')}
        assert result
        return result
for name in ('vein','ibif','cca'):
    r=run(baseline,name)
    new=run(candidate,name)
    print(name,len(r),'files identical',r==new,flush=True)
    assert r==new
print('case scheme steps retries low_order_steps max_rel_volume_error',flush=True)
for name in ('vein','ibif','cca'):
    for method in ('ghr_hll','godunov_piecewise','dot'):
        result=run(candidate,name,method)
        print(name,method,*result,flush=True)
        if result[3] >= 1.e-10:
            raise AssertionError(f'{name} {method}: volume residual {result[3]}')
