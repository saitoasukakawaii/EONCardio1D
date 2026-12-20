"""High-Re Y grid study. Reprocess all snapshots or repeat the CUDA runs.

The matched grids are separate CFD solves, not interpolated loss coefficients.
The archived fixed-head sweeps are retained as diagnostics and drive pilots.
"""
import argparse
import math
from pathlib import Path
from statistics import mean

import asymmetric as base
import grid_study as grid

HERE = Path(__file__).resolve().parent
RAW = 'high_re_snapshots.zip'
RADII = (10.24, 12.8, 16)
PREVIOUS = (0., .4012268658, .5892084141, .8587227565, 0.)
# (geometry, target, independently imposed density differences)
MATCHED = [
    (24,1200,(.00292021,.00280940,.00277668)),
    (24,1150,(.00272821,.00261454,.00256892)),
    (19,1150,(.00291,.00279524,.00270875)),
    (18,1200,(.00296575,.002854,.002814)),
    (19,1175,(.00301245,.002895,.00280737)),
    (24,1175,(.00282268,.00271197,.0026728)),
    (17,1100,(.00296464,.002828,.002765)),
    (14,1175,(.002803,.002706,.00272)),
    (21,1175,(.00291589,.00278918,.00267)),
    (24,1225,(.003020,.002910,.002875)),
    (24,1250,(.003121,.003012,.002978)),
    (26,1150,(.002867,.002752,.002666)),
    (26,1175,(.002953,.002836,.00274)),
    (27,1150,(.002952,.002838,.002751)),
    (28,1150,(.002927,.002812,.002726)),
    (29,1150,(.002928,.002813,.002727)),
]


def case(i,r,d,profile=False):
    if not profile:
        return grid.case(i,d,r,duration=5200)
    steps = 5000*r
    return f's{i}-{r}-{d}-5.6e-05-{steps}profile', i,r,d,round(.000056*r,11),steps


def studies():
    for i in range(26):
        radii = RADII
        if i < 14:
            yield 'pressure-secondary',i,0,[case(i,r,.00285) for r in (9,12,16)]
            radii += (20,)
            if i in (3,5,9,0):
                radii += (25,)
            yield 'profile',i,0,[case(i,r,.032,True) for r in (8,12,18)]
        else:
            yield 'pressure-low',i,0,[case(i,r,.0024) for r in RADII]
            if i in (18,19,14,21,15,16,24,25):
                yield 'pressure-wide',i,0,[case(i,r,.0024) for r in grid.RADII]
        yield 'pressure',i,0,[case(i,r,.00285) for r in radii]
    for i,target,drives in MATCHED:
        if len(drives)!=len(RADII):
            raise ValueError('a pressure is required on every mesh')
        yield 'matched',i,target,[case(i,r,d) for r,d in zip(RADII,drives)]
        if (i==24 and target>=1200) or i in (19,26,29):
            yield 'full',i,target,[grid.case(i,d,r,'curved',5200)
                                   for r,d in zip(RADII,drives)]


def jobs():
    data = {job[0]:job for _,_,_,family in studies() for job in family}
    for d in (.002998,.00306,.00312):
        c = grid.case(24,d,12.8,'curved',5200)
        data[c[0]] = c
    for i in (24,18,19,14,17,21):
        for d in (.003,.00315):
            c = case(i,10.24,d)
            data[c[0]] = c
    return list(data.values())


def bulk(rows):
    # The exported flux sums rho*u over a slab and divides by R. Integrate
    # over all five slabs before normalizing by the analytic area. In the
    # axial parent the exact sampled length is an integer count of planes.
    data = []
    for row in rows:
        i,j,r = row['geometry'],row['branch'],row['R']
        radius = r*base.GEOM[i][j+1] if j else r
        length = 5*r if j else math.ceil(8*r)-math.ceil(3*r)
        u = row['mass_flux']*5*r/(length*math.pi*radius**2*(1+3*row['p']))
        data.append(dict(row,u=u))
    # Keep the measured flux discrepancy. Do not force exact conservation.
    return base.measure(data)


def assess(stats):
    for kind,i,target,family in studies():
        for k in range(2,len(family)):
            triplet = family[k-2:k+1]
            c,m,f = [stats[job[0]] for job in triplet]
            ratio = f['R']/m['R']
            if not math.isclose(m['R']/c['R'],ratio):
                raise ValueError('unequal grid ratios')
            for j in (1,2):
                key,split = 'K'+str(j),'split'+str(j)
                row = dict(study=kind,geometry=i,target=target,branch=j,
                           coarse=c['case'],medium=m['case'],fine=f['case'],last=int(k==len(family)-1),
                           K0=c[key],K1=m[key],K2=f[key],Re=f['Re'],dRe='',dK='',dSplit='',
                           order='',GCI='',extrapolated='',status='incomplete')
                if all(a['status']!='incomplete' for a in (c,m,f)):
                    delta,p,gci,est = grid.convergence(c[key],m[key],f[key],ratio)
                    dr = abs(m['Re']/f['Re']-1)
                    ds = abs(m[split]-f[split])
                    bad = any(a['status']!='ok' for a in (c,m,f))
                    mismatch = target and max(abs(a['Re']/target-1) for a in (c,m,f))>.01
                    status = ('quality' if bad else 'off_target' if mismatch else 'low_Re' if f['Re']<=1000
                              else 'unresolved' if gci=='' else 'sensitive'
                              if delta>.05 or gci>.05 or dr>.03 or ds>.02 else 'pass')
                    row.update(dRe=dr,dK=delta,dSplit=ds,order=p,GCI=gci,extrapolated=est,status=status)
                yield row


def measurements(path):
    raw = grid.summarize(path,jobs())
    stats = grid.summarize(path,jobs(),bulk)
    for name,row in stats.items():
        other = raw[name]
        for key in ('K1','K2','Re'):
            row[key+'_voxel'] = other[key]
        row['boundary'] = 'profile' if name.endswith('profile') else 'pressure'
        row['drive'] = row.pop('drho')
    return stats,list(assess(stats))


def records(stats,comparison):
    for r in comparison:
        if r['study']!='matched' or not r['last'] or r['Re']=='':
            continue
        i,j = r['geometry'],r['branch']
        z = stats[r['fine']]
        a = z['ratio'+str(j)]
        angle = base.GEOM[i][j-1]
        kv = 1+a*a-2*a*math.cos(math.radians(angle))
        out = dict(geometry=i,target=r['target'],branch=j,grid=r['status'],Re=r['Re'],
                   angle=angle,ratio=base.GEOM[i][j+1],velocity_ratio=a,K_velocity=kv,K=r['K2'])
        out['previous'] = sum(x*y for x,y in zip(PREVIOUS,base.basis(out)))
        yield out



def predict(r, beta):
    return sum(b*v for b,v in zip(beta,base.basis(r)))


def refit(train):
    """Relative NNLS with only turning and area coefficients free.

    The velocity-ratio contribution is frozen at the previous fit. Enumerate
    the two axes and the interior, including the zero correction.
    """
    if not train:
        raise ValueError('no paired training cases')
    fixed = list(PREVIOUS)
    fixed[1] = fixed[3] = 0.
    x = [base.basis(r)[1]/r['K'] for r in train]
    y = [base.basis(r)[3]/r['K'] for r in train]
    z = [1-predict(r,fixed)/r['K'] for r in train]

    def dot(a,b):
        return math.fsum(t*u for t,u in zip(a,b))

    xx,xy,yy,xz,yz = dot(x,x),dot(x,y),dot(y,y),dot(x,z),dot(y,z)
    candidates = [(0.,0.)]
    if xx:
        candidates.append((max(0.,xz/xx),0.))
    if yy:
        candidates.append((0.,max(0.,yz/yy)))
    det = xx*yy-xy*xy
    if det>1.e-12*xx*yy:
        a,b = (xz*yy-yz*xy)/det,(yz*xx-xz*xy)/det
        if min(a,b)>=0:
            candidates.append((a,b))

    def cost(pair):
        a,b = pair
        return math.fsum((a*u+b*v-t)**2 for u,v,t in zip(x,y,z))

    fixed[1],fixed[3] = min(candidates,key=cost)
    return fixed


def evaluate(path,output=None):
    stats,comparison = measurements(path)
    # A contrary full-domain result must not be counted as a second sample
    # or ignored when choosing the symmetry-reduced case.
    full = {(r['geometry'],r['target'],r['branch']):r for r in comparison if r['study']=='full'}
    passed = set()
    for r in comparison:
        if r['study']!='matched':
            continue
        key = r['geometry'],r['target'],r['branch']
        if key in full:
            other = full[key]
            if other['status']!='pass' or not r['K2'] or abs(other['K2']/r['K2']-1)>.01:
                r['status'] = 'failed_full'
        if key in full and r['status']=='pass':
            passed.add(key)
    data = list(records(stats,comparison))
    for r in data:
        r['paired'] = int(all((r['geometry'],r['target'],j) in passed for j in (1,2)))
    train = [r for r in data if r['paired']]
    groups = sorted({r['geometry'] for r in train})
    if len(groups)<2:
        raise ValueError('need two distinct paired geometries for leave-one-geometry-out')
    beta = refit(train)
    holdout = {i:refit([r for r in train if r['geometry']!=i]) for i in groups}
    for r in data:
        r['refit'] = predict(r,beta)
        r['left_out'] = predict(r,holdout[r['geometry']]) if r['paired'] else ''
        r['previous_error'] = abs(r['previous']/r['K']-1)
        r['refit_error'] = abs(r['refit']/r['K']-1)
        r['left_out_error'] = abs(r['left_out']/r['K']-1) if r['paired'] else ''
    print('runs',len(stats),'quality',sum(x['status']=='ok' for x in stats.values()),
          'incomplete',sum(x['status']=='incomplete' for x in stats.values()))
    print('paired',[(r['geometry'],r['target']) for r in train if r['branch']==1])
    print('lossFit',[round(v,10) for v in beta])
    print('Re range',min(r['Re'] for r in train),max(r['Re'] for r in train))
    for label in ('previous_error','refit_error','left_out_error'):
        print(label,'mean and max',mean(r[label] for r in train),max(r[label] for r in train))
    if output:
        output.mkdir(parents=True,exist_ok=True)
        base.write(output/'high_re_runs.csv',list(stats.values()))
        base.write(output/'high_re_gci.csv',comparison)
        base.write(output/'high_re_fit.csv',data)
    return stats,comparison,data,beta


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--raw',type=Path)
    source.add_argument('--binary',type=Path)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    path = HERE/RAW
    if args.raw or args.binary:
        if not args.output:
            parser.error('specify --output for a new sweep')
        args.output.mkdir(parents=True,exist_ok=True)
        path = args.output/RAW
        grid.archive(args.raw,path,args.binary,jobs())
    evaluate(path,args.output)
