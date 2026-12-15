"""Independent SciPy replay of examples/pairedTree.yaml, run with trace.csv.
Uses scaled Bessel functions and full nodal Schur complements. SI units.
"""
import sys
from functools import lru_cache
import numpy as np
from scipy.special import ive
from scipy.signal import fftconvolve

def reference(s):
    alpha=(1+.41**1.38)**(-1/2.76)
    beta=alpha*np.sqrt(.41)
    @lru_cache(None)
    def bed(i,j):
        r=.002*alpha**i*beta**j
        area=np.pi*r*r
        x=r*np.sqrt(1060*s/.004)
        z=1060*s/area*ive(0,x)/ive(2,x)
        k=np.sqrt(z*s*1.5*area/26000)
        def segment(length):
            d=k/z/np.tanh(k*length)
            b=-k/z/np.sinh(k*length)
            return np.array([[d,b],[b,d]])
        cm=100*r
        a=segment(.01*(15.75*cm**1.1 if cm>=.005 else 1.79*cm**.47))
        v=segment(14.54*r)
        # Condense either one common tip or two interior junctions.
        n=3 if r<=.00005 else 4
        matrix=np.zeros((n,n,len(s)),complex)
        matrix[:2,:2]+=a
        matrix[-2:,-2:]+=v
        if n==4:
            matrix[1:3,1:3]+=bed(i+1,j)+bed(i,j+1)
        for _ in range(n-2):
            col=matrix[:,1:2]
            matrix=np.delete(np.delete(matrix-col*col.transpose(1,0,2)/matrix[1,1],1,0),1,1)
        return matrix
    result=bed(0,0)
    bed.cache_clear()
    return result

def audit(path):
    trace=np.genfromtxt(path,names=True,delimiter=',')
    n=len(trace)
    h=trace['time_s'][0]
    assert np.allclose(trace['time_s'],h*np.arange(1,n+1))
    # Use a different contour and transform length from the production code.
    m=5*n
    radius=1.e-13**(1/m)
    s=(1-radius*np.exp(-2j*np.pi*np.arange(m//2+1)/m))/h
    w=np.fft.irfft(reference(s),n=m,axis=-1)[:,:,:n]/radius**np.arange(n)
    @lru_cache(None)
    def resistance(i,j):
        a=(1+.41**1.38)**(-1/2.76)
        r=.002*a**(i+j)*.41**(.5*j)
        cm=100*r
        la=.01*(15.75*cm**1.1 if cm>=.005 else 1.79*cm**.47)
        local=8*.004*(la+14.54*r)/(np.pi*r**4)
        if r<=.00005:
            return local
        return local+1/(1/resistance(i+1,j)+1/resistance(i,j+1))
    q0=400/resistance(0,0)
    p=[trace['P2_Pa']-800,trace['P3_Pa']-400]
    q=np.array([q0,-q0])[:,None]+np.array([
        sum(fftconvolve(w[i,j],p[j])[:n] for j in range(2)) for i in range(2)])
    error=np.max(np.abs(q-[trace['Q2_out_m3s'],trace['Q3_out_m3s']]))
    assert np.max(abs(trace['Q1_out_m3s']+trace['Q4_out_m3s']))<1e-18
    # Reconstruct the initial inventory from the native first-step balance.
    vol=trace['volume1D_m3']
    initial=vol[0]+h*(trace['Q2_out_m3s'][0]+trace['Q3_out_m3s'][0])-trace['residual1D_m3'][0]
    drift=np.max(abs(vol-initial+h*np.cumsum(q[0]+q[1])))
    print(f'max flow error {error:.5g} m3/s, max inventory drift {drift:.5g} m3')
    assert error<2.e-15 and drift<2.e-15
    assert np.mean(q[0])>0>np.mean(q[1])

if __name__=='__main__':
    audit(sys.argv[1])
