"""Independent periodic reconstruction of Reymond Eqs. 7–8 and 11–12.

Use every resolved DFT mode, Bessel velocity profiles and radial integration.
No Womersley poles, exponential recurrences or fitted transfer functions.
"""

import math
import numpy as np
from scipy.special import ive

# Integrate across equal-area coordinate (r/R)^2 in [0,1].
_nodes, _weights = np.polynomial.legendre.leggauss(64)
RADII = np.sqrt(.5*(1.+_nodes))
WEIGHTS = .5*_weights


def periodic(q, elastic, radius, a, period, rho, mu):
    n=len(q)
    if n<4 or n!=len(elastic) or n%2 or min(radius,period,rho,mu)<=0.:
        raise ValueError("invalid profile reference")
    area=math.pi*radius*radius
    s=2j*math.pi*np.fft.rfftfreq(n,period/n)
    z=np.sqrt(s[1:]*rho*radius**2/mu)
    Q=np.fft.rfft(q)
    den=ive(2,z)
    gain=np.r_[4.,z*ive(1,z)/den]
    stress=np.fft.irfft(-mu*Q*gain/(area*radius),n)
    # Restore relative scaling of the two exponentially scaled I0 arrays.
    w=z[:,None]*RADII
    u=(ive(0,z)[:,None]-ive(0,w)*np.exp(w.real-z.real[:,None]))/den[:,None]
    profile=np.vstack((2.*(1.-RADII**2),u))
    if np.max(np.abs(profile@WEIGHTS-1.))>1.e-9:
        raise ValueError("radial quadrature did not integrate Q")
    field=np.fft.irfft(Q[:,None]*profile/area,n,axis=0)
    flux=area*(field*field@WEIGHTS)
    J=np.log((s+1./.00081)/(s+1./.41))
    creep=np.fft.irfft(a*J*np.fft.rfft(elastic-area),n)
    return stress,flux,creep


def relative(test,reference):
    norm=np.linalg.norm(reference)
    if norm<=0.:
        raise ValueError("zero spectral reference")
    return float(100.*np.linalg.norm(test-reference)/norm)


def check_sites(case, out):
    n=case["solver"]["steps_per_cycle"]
    x=np.loadtxt(out/"waveforms.csv",skiprows=1,delimiter=",").reshape(n+1,-1,8)
    probes=[v for v in case["network"] if v["label"] in case["solver"]["observe"]]
    # Both ends of the segment after the valve are sensitive to transients.
    for i,v in enumerate(probes):
        label=v["label"]
        if label not in {"v1","v95","v18","v41","v42","v46","v8","v5","v12","v6","v70","v87"}:
            continue
        for j in (range(3) if label in {"v1","v95"} else [1]):
            q, area, elastic, stress, flux=x[:-1,3*i+j,3:].T
            r=v["Rp"]+.5*j*(v["Rd"]-v["Rp"])
            a,b,c=periodic(q,elastic,r,v["creep"],case["solver"]["Period"],
                           case["blood"]["rho"],case["blood"]["mu"])
            yield dict(label=label,fraction=.5*j,shear_pct=relative(stress,a),
                       integral_u2_pct=relative(flux,b),creep_pct=relative(area-elastic,c))
