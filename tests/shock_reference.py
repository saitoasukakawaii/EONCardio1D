"""Independent reference by quadrature and SciPy nonlinear solves. SI. Python >=3.10."""
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq,root
import sys
from functools import lru_cache
from math import sqrt
# tuples a0,K,pe,rho,m,n
a=(.000314,20005.,0.,1000.,.5,0)
v=(.000314,333.,0.,1000.,10.,-1.5)
g=(.00062706,58725.,9999.15,1050.,.5,0)
h=(.00031353,587250.,11332.37,1050.,.5,0)
def rest(k):return (k[0]*(1+(10665.76-k[2])/k[1])**2,0)
cases={
'A1':(.5,.25,.05,a,a,(.00035,0),(.00030,0)),
'A2':(.5,.25,.04,a,a,(.001,0),(.0001,0)),
'V6':(.5,.15,.15,v,v,(.00019,1),(.00022,.5)),
'COL':(.5,.25,.02,a,a,(.000314,8),(.000314,-8)),
'EXT':(.5,.25,.012,a,a,(.001,0),(.00001,0)),
'WB':(.2,.1,.1,g,h,rest(g),rest(h)),
'T1early':(.2,.1,.004,g,h,(.00062706*1.0228,0),(.00031353*.9977,0)),
'J2':(.2,.06,.007,(.000156765,58725,3999.66,1050,.5,0),(.00031353,587250,0,1050,.5,0),(.000156765*1.6,1),(.00031353*1.05,0)),
'J3':(.2,.06,.025,(.00011,5,1333.22,1050,10,-1.5),(.00013,50,666.61,1050,10,-1.5),(.000099,0),(.000208,0))}
def law(A,k):
    a0,K,pe,rho,m,n=k
    x=A/a0
    return (K*(x**m-x**n)+pe,sqrt(K/rho*(m*x**m-n*x**n)),K*A/rho*(m*x**m/(m+1)-n*x**n/(n+1)))
def wave(A,B,k):
    if A>B:return sqrt(max(0,(law(A,k)[2]-law(B,k)[2])*(1/B-1/A)))
    return quad(lambda s:law(s,k)[1]/s,B,A,epsabs=1e-13)[0]
@lru_cache(None)
def stars(name):
    L,gate,t,ml,mr,l,r=cases[name]
    if name=='WB':return l,r
    if ml==mr:
        z=brentq(lambda A:wave(A,l[0],ml)+wave(A,r[0],mr)+r[1]-l[1],min(l[0],r[0])*.1,max(l[0],r[0])*12,xtol=1e-18)
        return ((z,l[1]-wave(z,l[0],ml)),)*2
    def states(y):
        x,z=np.exp(y)*[l[0],r[0]]
        return (x,l[1]-wave(x,l[0],ml)),(z,r[1]+wave(z,r[0],mr))
    def eq(y):
        (x,u),(z,w)=states(y)
        return [(x*u-z*w)*1e4,(law(x,ml)[0]-law(z,mr)[0])/ml[3]+.5*(u*u-w*w)]
    fit=root(eq,[.6,0] if name=='J3' else [0,0],tol=1e-11)
    assert np.linalg.norm(eq(fit.x))<1e-10
    return states(fit.x)
def sample(z,sign,b,s,k):
    B,w=b;A,u=s
    if A==B:return b
    if A>B:
        S=(A*u-B*w)/(A-B)
        return b if sign*(z-S)>0 else s
    if sign*(z-w)>=law(B,k)[1]:return b
    if sign*(z-u)<=law(A,k)[1]:return s
    x=brentq(lambda q:w+sign*(wave(q,B,k)+law(q,k)[1])-z,A,B,xtol=2e-18)
    return x,w+sign*wave(x,B,k)
@lru_cache(None)
def reference(name,n):
    L,gate,t,ml,mr,l,r=cases[name];sl,sr=stars(name)
    dx=L/n
    # In each material d[(x-gate)*U - t*F]/dx = U. RH cancels the internal jump.
    def primitive(x,side,b,s,m):
        z=(x-gate)/t
        if ml==mr:
            # The fan tail can cross xi=0. Split on the contact speed.
            side,b,s=(-1,l,sl) if z<sl[1] else (1,r,sr)
        A,u=sample(z,side,b,s,m)
        return (x-gate)*np.array([A,A*u])-t*np.array([A*u,A*u*u+law(A,m)[2]])
    cut=round(gate/dx);P=[]
    for j,k,side,b,s,m in [(0,cut,-1,l,sl,ml),(cut,n,1,r,sr,mr)]:
        P.extend(np.diff([primitive(i*dx,side,b,s,m) for i in range(j,k+1)],axis=0)/dx)
    P=np.array(P)
    assert np.min(P[:,0])>0
    if name!='J3':
        assert abs(sum(P[:,0])*dx-(gate*l[0]+(L-gate)*r[0]+t*(l[0]*l[1]-r[0]*r[1])))<1e-13
    return P
def run(prefix):
    rows=pd.read_csv(prefix+'_runs.csv');cells=pd.read_csv(prefix+'_cells.csv',converters={'A':float,'Q':float})
    out=[]; refs=[]
    for name in cases:
        L,g,t,ml,mr,l,r=cases[name];sl,sr=stars(name)
        print(name,'star A,u',sl,sr)
        if name in ['J2','J3']:
            tab=[.00027010,.5553,.00033792,.4438] if name=='J2' else [.00018075,-.7170,.00018159,-.7137]
            assert np.allclose([*sl,*sr],tab,rtol=2e-4,atol=1.e-11)
        for n in sorted(rows.N.unique()):
            ref=reference(name,n)
            refs += [(name,n,j,*v) for j,v in enumerate(ref)]
    for item in rows.itertuples():
        name,n,scheme,cfl=item.case,item.N,item.method,item.CFL
        w=cells.query('case==@name and N==@n and method==@scheme and CFL==@cfl')
        assert len(w)==n
        A=w.A.to_numpy();Q=w.Q.to_numpy()
        metrics={'final_max_abs_Q':max(abs(Q))}
        if item.status=='ok' and name in cases:
            L,g,t,ml,mr,l,r=cases[name];sl,sr=stars(name)
            ref=reference(name,n)
            assert abs(t-item.time)<1e-12
            metrics.update(A_rel_L1=sum(abs(A-ref[:,0]))/sum(ref[:,0]),Q_mean_abs_error=np.mean(abs(Q-ref[:,1])))
            dx=L/n; x=(np.arange(n)+.5)*dx
            for side,b,s,sgn in [('left',l,sl,-1),('right',r,sr,1)]:
                if s[0]<=b[0]:continue
                speed=(s[0]*s[1]-b[0]*b[1])/(s[0]-b[0])
                xp=g+t*speed
                if not 0<xp<L:raise ValueError('shock outside domain')
                y=(A-b[0])/(s[0]-b[0])
                ids=np.where(((y[1:]-.5)*(y[:-1]-.5)<=0)&(sgn*np.diff(y)<0))[0]
                if len(ids)==0:continue
                j=min(ids,key=lambda j:abs((j+1)*dx-xp))
                pos=x[j]+dx*(.5-y[j])/(y[j+1]-y[j])
                # Keep the opposite rarefaction out of the shock diagnostic.
                # For EXT on 100 cells its tail is less than 10 cells away.
                radius=min(10*dx,.7*abs(xp-g))
                opposite=l if sgn>0 else r
                if ml==mr and s[0]<opposite[0]:
                    tail=g+t*(s[1]-sgn*law(s[0],ml)[1])
                    radius=min(radius,.7*abs(xp-tail))
                use=np.abs(x-xp)<radius
                ref_y=(ref[use,0]-b[0])/(s[0]-b[0])
                assert len(ref_y) and ref_y.min()>-1.e-8 and ref_y.max()<1.+1.e-8, (name,n,side)
                metrics.update({side+'_exact_speed':speed,side+'_position_err_cells':(pos-xp)/dx,
                                side+'_overshoot':max(0,np.max(y[use])-1.,-np.min(y[use]))})
        out.append(metrics)
    df=pd.concat([rows,pd.DataFrame(out)],axis=1)
    df.to_csv(prefix+'_metrics.csv',index=False)
    pd.DataFrame(refs,columns=['case','N','j','A','Q']).to_csv(prefix+'_exact.csv',index=False)
    check=df.query("method=='godunov2'")
    assert (check.status=='ok').all() and (check.min_A>0).all() and max(abs(check.vol_residual))<1.e-11
    assert check[check.case=='WB'].final_max_abs_Q.max()<1e-12
    for name in ('A1','A2','J2','J3','V6','EXT','COL'):
        err=check[check.case==name].sort_values('N').A_rel_L1.to_numpy()
        assert len(err)>=3 and err[-1]<err[0] and err[-1]<.015,(name,err)
    print('Reference checks passed')
if __name__=='__main__':run(sys.argv[1])
