#!/usr/bin/env python3
"""Independent Kroon (2012), doi:10.1155/2012/156094, Eqs. 3–5.
SI units. Constitutive reference only, not an EON production wall law or a
reproduction of the 60-artery network. Transmural pressure is in Pa.
"""
from dataclasses import dataclass
import math

@dataclass(frozen=True)
class Wall:
    radius: float
    thickness: float
    young: float
    poisson: float = .5
    p0: float = 13300.
    p1: float = 2700.
    p2: float = 4000.
    beta1: float = .4
    beta2: float = 5.

    def __post_init__(self):
        values = (self.radius,self.thickness,self.young,self.poisson,self.p0,
                  self.p1,self.p2,self.beta1,self.beta2)
        if not all(map(math.isfinite,values)) or min(self.radius,self.thickness,self.young,self.p2,self.beta1)<=0 or self.beta2<0 or not 0<=self.poisson<1:
            raise ValueError('invalid wall parameters')

    @property
    def a0(self): return math.pi*self.radius**2

    @property
    def ca(self): return 2*math.pi*(1-self.poisson**2)*self.radius**3/(self.thickness*self.young)

    def compliance(self,p):
        if not math.isfinite(p): raise ValueError('nonfinite pressure')
        return self.ca*(self.beta1+self.beta2/(1+((p-self.p1)/self.p2)**2))

    def area(self,p):
        if not math.isfinite(p): raise ValueError('nonfinite pressure')
        area=self.a0+self.ca*(self.beta1*(p-self.p0)+self.beta2*self.p2*(math.atan((p-self.p1)/self.p2)-math.atan((self.p0-self.p1)/self.p2)))
        if not math.isfinite(area) or area<=0: raise ValueError('outside positive-area branch')
        return area

    def pressure(self,area):
        if not math.isfinite(area) or area<=0: raise ValueError('invalid area')
        # Since dA/dp >= ca*beta1 > 0, the inverse lies in this bracket.
        # Use the unguarded analytic area for the bracket, which can cross A=0.
        def raw(p):
            return self.a0+self.ca*(self.beta1*(p-self.p0)+self.beta2*self.p2*(math.atan((p-self.p1)/self.p2)-math.atan((self.p0-self.p1)/self.p2)))
        d=(area-self.a0)/(self.ca*self.beta1)
        lo,hi=sorted((self.p0,self.p0+d))
        for _ in range(100):
            mid=lo+(hi-lo)/2
            if raw(mid)<area: lo=mid
            else: hi=mid
            if hi-lo<=1e-10*max(1.,abs(mid)): break
        return lo+(hi-lo)/2

    def wave_speed(self,p,rho):
        """Intrinsic elastic speed; excludes Eq. 3 pressure-gradient shear
        and advective contributions; not the full Kroon flux eigenvalue."""
        if not math.isfinite(rho) or rho<=0: raise ValueError('invalid density')
        return math.sqrt(self.area(p)/(rho*self.compliance(p)))


def profile(a0,rho,viscosity,period):
    """Kroon Eq. (3–4); zeta is frozen at the reference cross-section."""
    if not all(math.isfinite(v) and v>0 for v in (a0,rho,viscosity,period)):
        raise ValueError('positive profile parameters required')
    alpha=math.sqrt(2*a0*rho/(period*viscosity))
    z=max(0.,1-math.sqrt(2)/alpha)**2
    x=1-z
    if x<=0: raise ValueError('unrepresentable boundary-layer fraction')
    if z==0: delta=2.
    elif x<.01:
        delta=2*sum(x**(n-2)/(n*(n-1)) for n in range(2,12))
    else: delta=2*(x+z*math.log(z))/x**2
    return alpha,z,delta


def shear(area,flow,dpdx,viscosity,zeta):
    if not all(map(math.isfinite,(area,flow,dpdx,viscosity,zeta))) or area<=0 or viscosity<=0 or not 0<=zeta<1:
        raise ValueError('invalid shear inputs')
    a=math.sqrt(area/math.pi)
    return -2*viscosity*flow/((1-zeta)*a*area)+a*(1-zeta)*dpdx/4
