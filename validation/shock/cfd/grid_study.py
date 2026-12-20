"""Paired-grid verification and refit for the asymmetric pressure-driven Y.

Replay the archived face samples with Python alone. --binary runs the actual
CUDA sweep and writes a fresh archive in --output.
"""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import asymmetric as base

HERE = Path(__file__).resolve().parent
RAW = 'grid_snapshots.zip'
RADII = (10, 14, 19.6)
OLD = (.1305439205,.34011906,.8524642573,.9830705386,0.)


def families():
    for i in range(14):
        yield i, .0016
    for d in (.0021,.0026,.0034):
        for i in (1,4,5):
            yield i,d
    for i in (9,7,3):
        yield i,.0026


def case(i,d,r,mode='mirror',duration=6500):
    steps = 100*round(duration*r/100)
    return (f's{i}-{r}-{d}-6e-05-{steps}{mode}',i,r,d,round(.00006*r,11),steps)


def jobs():
    for i,d in families():
        for r in RADII:
            yield case(i,d,r)
    yield case(4,.0016,27.44)
    # Full-domain cross-check and the preliminary shorter, coarser sweep.
    for r in RADII:
        yield case(4,.0016,r,'curved')
    for i in range(8):
        for r in (9,12,16):
            yield case(i,.0016,r,duration=4400)


def archive(directory, output, binary=None, cases=None):
    with ZipFile(output,'w') as z:
        for name,i,r,d,nu,steps in jobs() if cases is None else cases:
            file = name+'.csv'
            if binary:
                mode = next(m for m in ('fullprofile','profile','curved','mirror') if name.endswith(m))
                print(name,flush=True)
                cmd = [binary.resolve(),*map(str,(*base.GEOM[i],r,d,nu,steps)),mode]
                p = subprocess.run(cmd,capture_output=True,text=True)
                if p.returncode and not (p.returncode==1 and 'unstable at' in p.stderr):
                    raise RuntimeError(p.stderr)
                text = p.stdout
            else:
                text = (directory/file).read_text(encoding='ascii')
            lines = text.splitlines()
            if len(lines)>750 or len(lines)%15:
                raise ValueError(file)
            for j,line in enumerate(lines):
                vals = list(map(float,line.split(',')))
                meta = [*base.GEOM[i],r,d,nu,steps*(51+j//15)//100,j%15//5,j%5]
                if len(vals)!=15 or vals[:10]!=meta or not all(map(math.isfinite,vals)):
                    raise ValueError((file,j))
            data = ''.join(line+'\n' for line in lines)
            z.writestr(ZipInfo(file),data.encode('ascii'),compress_type=ZIP_DEFLATED,compresslevel=9)


def summarize(path, cases=None, measure=base.measure):
    import zipfile
    runs = list(jobs() if cases is None else cases)
    with ZipFile(path) as z:
        if sorted(z.namelist())!=sorted(c[0]+'.csv' for c in runs):
            raise ValueError('incomplete grid manifest')
        raw = base.reduce_sections(zipfile.Path(z),runs)
    groups = {}
    for row in raw:
        groups.setdefault(row['case'],[]).append(row)
    stats = {}
    for name,i,r,d,nu,steps in runs:
        s = dict(case=name,geometry=i,R=r,drho=d,nu=nu,steps=steps,status='incomplete',
                 Re='',mass='',mach='',drift='',K1='',K2='',split1='',split2='',ratio1='',ratio2='')
        stats[name] = s
        if name not in groups:
            continue
        rows = groups[name]
        first,m0,x = measure(rows[:15])
        re,m1,y = measure(rows[15:])
        ma = max(row['mach'] for row in rows)
        drift = max(abs(first/re-1),*(abs(a[0]/b[0]-1) for a,b in zip(x,y)))
        ok = (500<re<1500 and max(m0,m1)<.01 and ma<.14 and drift<.02
              and all(k>0 and 0<f<1 for k,_,f in y))
        s.update(status='ok' if ok else 'quality',Re=re,mass=max(m0,m1),mach=ma,drift=drift,
                 K1=y[0][0], K2=y[1][0],split1=y[0][2],split2=y[1][2],ratio1=y[0][1],ratio2=y[1][1])
    return stats


def convergence(c,m,f,ratio=1.4):
    # Only monotone, contracting differences support this Richardson estimate.
    # Cap observed p at two to avoid claiming tiny uncertainties from cancellation.
    diff = abs(m/f-1)
    if (c-m)*(m-f)<=0 or abs(c-m)<=abs(m-f):
        return diff,'','',''
    p = math.log((c-m)/(m-f))/math.log(ratio)
    den = ratio**min(2.,p)-1
    return diff,p,1.25*diff/den,f+(f-m)/den


def compare(stats,i,d,radii=RADII):
    group = [stats[case(i,d,r)[0]] for r in radii]
    for j in (1,2):
        key = 'K'+str(j)
        split = 'split'+str(j)
        c,m,f = group
        row = dict(geometry=i,drho=d,branch=j,R_fine=radii[-1],coarse=c[key],medium=m[key],fine=f[key],
                   dRe='',dSplit='',dK='',order='',GCI='',extrapolated='',status='incomplete')
        if all(a['status']!='incomplete' for a in group):
            delta,p,gci,est = convergence(c[key],m[key],f[key])
            dr = abs(m['Re']/f['Re']-1)
            ds = abs(m[split]-f[split])
            status = ('quality' if any(a['status']!='ok' for a in group)
                      else 'unresolved' if gci=='' else 'sensitive'
                      if delta>.05 or gci>.05 or dr>.03 or ds>.02 else 'pass')
            row.update(dRe=dr,dSplit=ds,dK=delta,order=p,GCI=gci,extrapolated=est,status=status)
        yield row


def evaluate(path, output=None):
    stats = summarize(path)
    comparison,records = [],[]
    for i,d in families():
        pair = list(compare(stats,i,d))
        comparison.extend(pair)
        f = stats[case(i,d,RADII[-1])[0]]
        if f['status']!='ok':
            continue
        role = 'test' if i in base.HOLDOUT else 'train'
        for row in pair:
            j = row['branch']
            a = f['ratio'+str(j)]
            angle = base.GEOM[i][j-1]
            kval = 1+a*a-2*a*math.cos(math.radians(angle))
            rec = dict(geometry=i,drho=d,group=role,branch=j,grid=row['status'],angle=angle,
                       ratio=base.GEOM[i][j+1],Re=f['Re'],velocity_ratio=a,K=f['K'+str(j)],K_velocity=kval)
            rec['previous'] = sum(x*y for x,y in zip(OLD,base.basis(rec)))
            records.append(rec)
    # Fourth grid has a different comparison triplet. Never count it twice in the fit.
    extra = list(compare(stats,4,.0016,(14,19.6,27.44)))
    # A third-grid pass cannot override contrary fourth-grid evidence.
    for r in records:
        if (r['geometry']==4 and r['drho']==.0016 and
                extra[r['branch']-1]['status']!='pass'):
            r['grid']='failed_recheck'
    verified = {(r['geometry'],r['drho'],r['branch']) for r in records if r['grid']=='pass'}
    for r in comparison+extra:
        r['retained'] = int((r['geometry'],r['drho'],r['branch']) in verified)
    coef = base.fit(records)
    # A separately identifiable one-parameter correction uses only certified
    # training branches. The five-parameter model uses all accepted fine runs.
    ratios = [r['previous']/r['K'] for r in records if r['grid']=='pass' and r['group']=='train']
    if len(ratios)<2:
        raise ValueError('insufficient monotone training data')
    scale = sum(ratios)/sum(x*x for x in ratios)
    for r in records:
        r['scaled'] = scale*r['previous']
        r['scaled_error'] = abs(r['scaled']/r['K']-1)
    print('GCI-only scale and lossFit', scale, [round(scale*x,10) for x in OLD])
    print('grid lossFit', [round(x,10) for x in coef])
    print('grid status', {k:sum(r['status']==k for r in comparison)
                          for k in ('pass','sensitive','unresolved','incomplete','quality')})
    print('retained legs and complete pairs',len(verified),
          sum(all((i,d,j) in verified for j in (1,2)) for i,d in families()))
    print('fourth level', [(r['status'],r['dK'],r['GCI']) for r in extra])
    for label in ('train','test'):
        part = [r for r in records if r['group']==label]
        strict = [r for r in part if r['grid']=='pass']
        if strict:
            print(label,'verified legs, previous / scaled / refitted MAPE',len(strict),
                  mean(abs(r['previous']/r['K']-1) for r in strict),
                  mean(r['scaled_error'] for r in strict),mean(r['error'] for r in strict))
        print(label,'fine cases, previous and refitted MAPE, worst',len(part)//2,
              mean(abs(r['previous']/r['K']-1) for r in part),mean(r['error'] for r in part),
              max(r['error'] for r in part))
    print('fine Re range',min(r['Re'] for r in records),max(r['Re'] for r in records))
    for r in RADII:
        a,b = [stats[case(4,.0016,r,m)[0]] for m in ('mirror','curved')]
        print('mirror vs full',r,max(abs(a[k]/b[k]-1) for k in ('K1','K2','Re','split1','split2')))
    if output:
        output.mkdir(parents=True,exist_ok=True)
        base.write(output/'grid_runs.csv',list(stats.values()))
        base.write(output/'grid_gci.csv',comparison+extra)
        base.write(output/'grid_fit.csv',records)
    return stats,comparison,extra,records,coef


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--binary',type=Path,help='CUDA executable for a new sweep')
    source.add_argument('--raw',type=Path,help='per-run CSV directory to package')
    parser.add_argument('--output',type=Path,help='destination for generated tables')
    args = parser.parse_args()
    path = HERE/RAW
    if args.binary or args.raw:
        if not args.output:
            parser.error('specify --output for a new sweep')
        args.output.mkdir(parents=True,exist_ok=True)
        path = args.output/RAW
        archive(args.raw,path,args.binary)
    evaluate(path,args.output)
