"""Offline passive reduction of EON singleTree / pairedTree beds (SI)."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import argparse
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import yaml
from scipy.optimize import least_squares
from scipy.signal import find_peaks


def fit(data, pair, n, starts, iterations):
    s=data[1:,0]+1j*data[1:,1]  # exclude exact DC; last row is real s=1/dt
    rt=1/data[0,3] if pair else data[0,3]
    ct=data[0,2]
    target=(data[1:,3::2]+1j*data[1:,4::2])[:,:3 if pair else 1]
    target*=rt if pair else 1/rt
    harmonic=s.real==0
    freq=s[harmonic].imag/(2*np.pi)
    train=np.arange(1,len(s)+1)%4==0
    train[~harmonic]=True
    high=freq[-1]
    d=2 if pair else 1
    band=np.arange(n)>=max(1,n//3) if pair else np.zeros(n,dtype=bool)
    dc=(~band).astype(float)
    weight=np.ones((train.sum(),1))
    if pair:
        weight=weight*np.array([1.,3.,1.])
        weight[~harmonic[train]]*=.35
        weight[-1]*=3.
    else:
        weight[~harmonic[train]]=.1
    # a,b are signed transformer weights scaled by sqrt(R/Rdc).
    # A single normalization makes the differential DC resistance exact.
    def model(u,grid,jac=False):
        rp=np.exp(u[:d])
        coeff=u[d:].reshape(d+2,n)
        a=coeff[0]
        b=coeff[1] if pair else np.zeros(n)
        f,q=np.exp(coeff[-2:])
        x=grid[:,None]/(2*np.pi*f)
        den=1+x/q+x*x
        h=(1+x*q)/den
        h[:,band]=(x/q/den)[:,band]
        norm=rp.sum()+np.sum(dc*(a-b)**2)
        vec=np.stack([a*a,a*b,b*b],axis=1) if pair else (a*a)[:,None]
        reg=(h@vec+(np.array([rp[0],0.,rp[1]]) if pair else rp))/norm
        if pair:
            A,B,D=(reg+1/(grid[:,None]*rt*ct)).T
            y=np.stack([D,-B,A],axis=1)/(A*D-B*B)[:,None]
        else:
            y=reg
        if not jac:
            return y
        # Packed symmetric coordinates aa,av,vv. dY = -Y dZ Y.
        cols=np.zeros((len(grid),vec.shape[1],len(u)),complex)
        cols[:,0,0]=rp[0]
        if pair:
            cols[:,2,1]=rp[1]
        cols[:,0,d:d+n]=h*(2*a)
        dn=np.zeros(len(u))
        dn[:d]=rp
        dn[d:d+n]=2*dc*(a-b)
        if pair:
            cols[:,1,d:d+n]=h*b
            cols[:,1,d+n:d+2*n]=h*a
            cols[:,2,d+n:d+2*n]=h*(2*b)
            dn[d+n:d+2*n]=-2*dc*(a-b)
        df=(h*(x/q+2*x*x)-x*q)/den
        dq=(x*q+h*x/q)/den
        df[:,band]=((h*(x/q+2*x*x)-x/q)/den)[:,band]
        dq[:,band]=((h*x/q-x/q)/den)[:,band]
        cols[:,:,-2*n:-n]=df[:,None,:]*vec.T
        cols[:,:,-n:]=dq[:,None,:]*vec.T
        cols=(cols-reg[:,:,None]*dn)/norm
        if pair:
            l,m,r=y.T
            change=-np.array([[l*l,2*l*m,m*m],[l*m,l*r+m*m,m*r],[m*m,2*m*r,r*r]])
            cols=np.moveaxis(change,2,0)@cols
        return cols

    def residual(u):
        diff=(model(u,s[train])-target[train])*weight
        return np.r_[diff.real.ravel(),diff.imag.ravel()]

    def derivative(u):
        j=model(u,s[train],True)*weight[:,:,None]
        return np.vstack((j.real.reshape(-1,len(u)),j.imag.reshape(-1,len(u))))

    rng=np.random.default_rng(42)
    lo=np.r_[np.full(d,-16.),np.full(d*n,-3.),np.full(n,np.log(freq[0]/5)),np.full(n,-4.)]
    hi=np.r_[np.full(d,2.),np.full(d*n,3.),np.full(n,np.log(20*high)),np.full(n,np.log(35.))]
    best=None
    for k in range(starts):
        if pair:
            f=np.geomspace(high/25,high*2,n)
            if n>=8:
                f[-2:]=max(high*2,s[-1].real/(2*np.pi))
            a,b=np.zeros(n),np.zeros(n)
            a[::2]=.25
            b[1::2]=.25
            a[0],b[0]=.43,-.43
            q=np.full(n,1.6)
            q[0]=.45
            start=np.r_[np.log([.03,.03]),a,b,np.log(f),np.log(q)]
        else:
            sample=train & harmonic
            peaks=freq[train[harmonic]][find_peaks(target[sample,0].real)[0]]
            f=np.geomspace(high/10,high*1.5,n)
            f[:min(n,len(peaks))]=peaks[:n]
            if n>=8:
                f[-1]=max(high*2,s[-1].real/(2*np.pi))
            start=np.r_[0.,np.full(n,.35),np.log(f),np.log(np.full(n,2.))]
        if k:
            start[d:d+d*n]+=rng.normal(0,.12,d*n)
            start[-2*n:]+=rng.normal(0,.45,2*n)
        result=least_squares(residual,np.clip(start,lo+.001,hi-.001),jac=derivative,
                             bounds=(lo,hi),max_nfev=iterations,ftol=1.e-10)
        if best is None or result.cost<best.cost:
            best=result
    u=best.x
    a=u[d:d+n]
    b=u[d+n:d+2*n] if pair else np.zeros(n)
    f,q=np.exp(u[-2*n:].reshape(2,n))
    rp=np.exp(u[:d])
    scale=rt/(rp.sum()+np.sum(dc*(a-b)**2))
    out={'type':'multiWK','Rp':float(rp[0]*scale)}
    if pair:
        out.update(Rv=float(rp[1]*scale),Ctotal=float(ct))
    out['sections']=[]
    for j in np.argsort(f):
        mag=np.hypot(a[j],b[j])
        if mag==0:
            continue
        r=scale*mag**2
        w=2*np.pi*f[j]
        section=dict(R=float(r),C=float(1/(w*q[j]*r)),I=float(r*q[j]/w))
        if band[j]:
            section.update(parallel=True,C=float(q[j]/(w*r)),I=float(r/(q[j]*w)))
        if pair:
            section.update(wa=float(a[j]/mag),wv=float(b[j]/mag))
        out['sections'].append(section)
    y=model(u,s)
    mult=np.array([1,np.sqrt(2),1]) if pair else np.ones(1)
    err=(y-target)*mult
    def rel(k):
        return float(np.linalg.norm(err[k])/np.linalg.norm(target[k]*mult))
    stats=dict(Rdc=float(rt),train=rel(train & (s.real==0)),holdout=rel(~train),
               maxPoint=float(np.max(np.linalg.norm(err[harmonic],axis=1)/np.linalg.norm(target[harmonic]*mult,axis=1))),
               BEcontour=rel(~harmonic),firstStep=rel(-1),evaluations=best.nfev)
    if pair:
        stats['transfer']=float(np.linalg.norm(err[~train,1])/np.linalg.norm(target[~train,1]*mult[1]))
    return out,stats,y/(rt if pair else 1/rt)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--exe',type=Path,required=True)
    p.add_argument('--sections',type=int,default=16)
    p.add_argument('--fmax',type=float,default=50.)
    p.add_argument('--bins',type=int,default=1000)
    p.add_argument('--starts',type=int,default=3)
    p.add_argument('--iterations',type=int,default=500)
    args=p.parse_args()
    if args.output.resolve()==args.source.resolve() or min(args.sections,args.starts,args.iterations)<1 or args.bins<16:
        p.error('choose a distinct output path and positive fit settings (bins >= 16)')
    if args.output.suffix.lower() not in ('.yaml','.yml') or args.output.with_suffix('.metrics.yaml').resolve()==args.source.resolve():
        p.error('use a separate .yaml output and metrics file')
    cfg=yaml.safe_load(args.source.read_text(encoding='utf-8'))
    beds=cfg['microcirculation']['beds']
    report={}
    for i,b in enumerate(beds):
        if b['type'] not in ('singleTree','pairedTree'):
            continue
        pair=b['type']=='pairedTree'
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'samples.csv'
            subprocess.run([str(args.exe.resolve()),'--spectrum',str(args.source),str(i),
                            str(args.fmax),str(args.bins),str(path)],check=True)
            data=np.loadtxt(path,delimiter=',',skiprows=1)
        out,stats,y=fit(data,pair,args.sections,args.starts,args.iterations)
        for key in (['artery','vein','Pa0','Pv0'] if pair else ['artery','Pa0','Pout']):
            out[key]=b[key]
        if 'regulation' in b:
            out['regulation']=b['regulation']
        beds[i]=out
        stats.update(fmax=args.fmax,bins=args.bins,sections=len(out['sections']),starts=args.starts,
                     maxEvaluations=args.iterations,dt=cfg['microcirculation']['dt'])
        if stats["holdout"]>.01 or stats["maxPoint"]>.05:
            print("Warning: inspect spectral residuals before using this fit, bed",i)
        report[i]=stats
        print('bed',i,stats,flush=True)
        labels=['Yaa','Yav','Yvv'] if pair else ['Z']
        names=['Hz','training']+[v+'_'+k for v in labels for k in ('re','im','fit_re','fit_im')]
        data=data[:args.bins+1]
        y=y[:args.bins]
        cols=[data[1:,1]/(2*np.pi),np.arange(1,len(data))%4==0]
        for j in range(len(labels)):
            cols.extend([data[1:,3+2*j],data[1:,4+2*j],y[:,j].real,y[:,j].imag])
        np.savetxt(args.output.with_suffix(f'.bed{i}.csv'),np.column_stack(cols),
                   delimiter=',',header=','.join(names),comments='')
    if not report:
        p.error('no singleTree or pairedTree found')
    args.output.write_text(yaml.safe_dump(cfg,sort_keys=False,allow_unicode=True),encoding='utf-8')
    args.output.with_suffix('.metrics.yaml').write_text(yaml.safe_dump(report),encoding='utf-8')


if __name__=='__main__':
    main()
