#pragma once
// Opt-in shadow differentiation of the native arterial/venous FV step.
// The authoritative primal remains VesselPlan; every shadow step is
// checked against the actual reconstructed fields, face flux and update.
#include "Artery.h"
#include "KelvinVoigt.h"
#include "eoncardio1d/CharacteristicTangent.hpp"
#include "limiters.h"
#include <vector>
#include <array>
#include <limits>

namespace eon::cardio1d::arterial_tangent {
struct Unavailable {};
struct Dual {
    double v=0.,d=0.;
    Dual()=default;
    Dual(double value,double direction=0.):v(value),d(direction){}
};
inline Dual checked(Dual a){if(!std::isfinite(a.v)||!std::isfinite(a.d))throw Unavailable{};return a;}
inline Dual operator+(Dual a,Dual b){return checked({a.v+b.v,a.d+b.d});}
inline Dual operator-(Dual a,Dual b){return checked({a.v-b.v,a.d-b.d});}
inline Dual operator-(Dual a){return {-a.v,-a.d};}
inline Dual operator*(Dual a,Dual b){return checked({a.v*b.v,a.d*b.v+a.v*b.d});}
inline Dual operator/(Dual a,Dual b){
    if(b.v==0.)throw Unavailable{};
    const double q=a.v/b.v;return checked({q,(a.d-q*b.d)/b.v});
}
inline Dual root(Dual a){
    if(!(a.v>0.))throw Unavailable{};
    const double r=std::sqrt(a.v);return checked({r,a.d/(2*r)});
}
inline Dual power(Dual a,double exponent){
    if(!(a.v>0.))throw Unavailable{};
    const double r=std::pow(a.v,exponent);return checked({r,exponent*r*a.d/a.v});
}
inline Dual minimum(Dual a,Dual b){
    if(a.v==b.v&&a.d!=b.d)throw Unavailable{};
    return a.v<=b.v?a:b;
}
inline Dual speed(const Artery& v,Dual a,double a0,double beta){
    if(!(a.v>0.))throw Unavailable{};
    const double c=v.getWaveSpeed(a.v,a0,beta,v.rho);
    const double slope=v.isVein()?vein::dcda(a.v,a0,beta,v.rho):.25*c/a.v;
    return checked({c,slope*a.d});
}
inline Dual phi(const Artery& v,Dual a,double a0,double beta){
    const auto c=speed(v,a,a0,beta);
    return checked({v.isVein()?vein::phi(a.v,a0,beta,v.rho):Artery::arterialPhi(a.v,a0,beta,v.rho),c.v*c.v*a.d});
}
inline Dual momentum(const Artery& v,Dual q,Dual a,int face){
    return q*q/a+phi(v,a,v.A0Interface[face],v.betaInterface[face]);
}
// The pressure-balanced predictor limits the elastic pressure increment
// at cell centers, then inverts it with the material at each face.
inline Dual balanced_pressure(const Artery& v,Dual a,double a0,double beta){
    if(!(a.v>0.))throw Unavailable{};
    if(!v.isVein())return beta*(root(a/a0)-1.);
    return checked({vein::pressure(a.v,a0,beta),vein::dpda(a.v,a0,beta)*a.d});
}
inline Dual balanced_area(const Artery& v,Dual p,double a0,double beta){
    if(!v.isVein()){
        const auto ratio=1.+p/beta;
        if(!(ratio.v>0.))throw Unavailable{};
        return a0*ratio*ratio;
    }
    const double a=a0*vein::ratioFromPressure(p.v/beta);
    if(!(a>0.)||!std::isfinite(a))throw Unavailable{};
    const double slope=vein::dpda(a,a0,beta),back=vein::pressure(a,a0,beta);
    if(!std::isfinite(slope)||!(slope>0.)||!std::isfinite(back)||
       std::abs(back-p.v)>1e-10*std::max(beta,std::abs(p.v)))throw Unavailable{};
    // Implicit derivative of the converged monotone pressure inversion.
    return checked({a,p.d/slope});
}
inline Dual invariant(const Artery& v,Dual a,int face){
    if(!v.isVein())return checked({v.characteristic(a.v,face),v.characteristicDerivative(a.v,face)*a.d});
    if(!(a.v>0.))throw Unavailable{};
    const double a0=v.A0Interface[face],beta=v.betaInterface[face];
    const double z=std::log(a.v/a0),dz=a.d/a.v;
    if(z==0.)return checked({0.,std::sqrt(beta/v.rho*11.5)*dz});
    const double count=8.*std::abs(z);
    if(!std::isfinite(count)||count>10000.||
       (count==std::floor(count)&&dz!=0.))throw Unavailable{};
    const int n=static_cast<int>(std::ceil(count));
    // Differentiate the same eight-point quadrature on the fixed panel
    // branch rather than substitute the continuum integral derivative.
    constexpr double x[]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    constexpr double w[]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    const double half=z/(2*n);double sum=0.,dsum=0.;
    for(int j=0;j<n;++j)for(int i=0;i<4;++i)for(double sign:{-1.,1.}){
        const double factor=2*j+1+sign*x[i],q=factor*half;
        const vein::Powers powers(std::exp(q));
        const double slope=powers.slope(),f=std::sqrt(slope);
        sum+=w[i]*f;
        dsum+=w[i]*(100.*powers.expanded-2.25*powers.collapsed)/(2*f)*factor/(2*n);
    }
    return checked({v.characteristic(a.v,face),std::sqrt(beta/v.rho)*(sum/(2*n)+half*dsum)*dz});
}
inline Dual limiter(Dual a,Dual b,bool frozen=false){
    // Same denominator threshold and branch order as native superbee.
    // At a nonsmooth branch use the existing FD fallback, never publish a
    // single arbitrary directional derivative as a two-sided Jacobian.
    if(std::abs(b.v)<1e-22){
        if(!frozen&&(b.d!=0.||(a.v==0.&&a.d!=0.)))throw Unavailable{};
        return Dual{superbee(a.v>0.?double(INT_MAX):-double(INT_MAX))};
    }
    if(!frozen&&std::abs(b.v)==1e-22&&b.d!=0.)throw Unavailable{};
    const auto r=a/b;
    if(!frozen&&(r.v==0.||r.v==.5||r.v==1.)&&r.d!=0.)throw Unavailable{};
    if(r.v<=0.)return 0.;
    if(r.v<=.5)return 2.*r;
    if(r.v<=1.)return 1.;
    if(frozen){const auto a=r.v<=2.?r:Dual{2.};const auto b=2./(1.-kappaMUSCL+(1.+kappaMUSCL)*r);
        return a.v<=b.v?a:b;}
    return minimum(minimum(r,Dual{2.}),2./(1.-kappaMUSCL+(1.+kappaMUSCL)*r));
}
inline Dual mc_increment(Dual l,Dual r,bool frozen){
    // Match mcIncrement's active branch. An identically zero endpoint
    // difference fixes the slope to zero even when its neighbor changes.
    if(l.v==0.||r.v==0.){
        if(!frozen&&!(l.v==0.&&l.d==0.)&&!(r.v==0.&&r.d==0.))throw Unavailable{};
        return {};
    }
    if((l.v>0.)!=(r.v>0.))return {};
    const auto center=.5*(l+r);
    const auto edge=2.*(std::abs(l.v)<std::abs(r.v)?l:r);
    // As in reconstructCellDirections, freeze the centered branch on
    // active ties for fixed-field solves. Window Jacobians require a
    // unique slope derivative.
    if(!frozen&&center.v==edge.v&&center.d!=edge.d)throw Unavailable{};
    return mcIncrement(l.v,r.v)==center.v?center:edge;
}
inline void reconstruct(const std::vector<Dual>& x,double dx,std::vector<Dual>& left,
    std::vector<Dual>& right,std::vector<Dual>& slope,bool mc,bool frozen){
    const auto n=x.size();std::vector<Dual> d(n+1);
    for(std::size_t i=1;i<n;++i)d[i]=x[i]-x[i-1];
    for(std::size_t i=0;i<n;++i){
        if(mc){
            slope[i]=mc_increment(d[i],d[i+1],frozen)/dx;
            left[i]=x[i]-.5*dx*slope[i];right[i]=x[i]+.5*dx*slope[i];
            continue;
        }
        const auto f=limiter(d[i],d[i+1],frozen);
        const auto l=.5*f*((1.+kappaMUSCL)*d[i]+(1.-kappaMUSCL)*d[i+1])/dx;
        const auto r=.5*f*((1.-kappaMUSCL)*d[i]+(1.+kappaMUSCL)*d[i+1])/dx;
        slope[i]=.5*f*(d[i]+d[i+1])/dx;
        left[i]=x[i]-.5*dx*l;right[i]=x[i]+.5*dx*r;
    }
}
inline Dual shock_speed(Dual x,Dual y){
    // Stable factored divided difference of the native arterial potential.
    return (x/y)*root((2./3.)*(x+y*(y/(x+y))));
}
inline std::array<Dual,2> hll(const Artery& v,Dual al,Dual ql,Dual ar,Dual qr,int face){
    const auto a0=v.A0Interface[face],b=v.betaInterface[face];
    const auto ul=ql/al,ur=qr/ar,cl=speed(v,al,a0,b),cr=speed(v,ar,a0,b);
    if(v.isVein()){
        const auto sl=minimum(ul-cl,ur-cr),sr=-minimum(-ul-cl,-ur-cr);
        const auto fl=momentum(v,ql,al,face),fr=momentum(v,qr,ar,face);
        if((sl.v==0.&&sl.d!=0.)||(sr.v==0.&&sr.d!=0.))throw Unavailable{};
        if(sl.v>=0.)return {ql,fl};
        if(sr.v<0.)return {qr,fr};
        return {(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl),
                (sr*fl-sl*fr+sl*sr*(qr-ql))/(sr-sl)};
    }
    const auto ch=.5*(cr+cl)-.125*(ur-ul),x=ch*ch;
    const double ah=Artery::arterialAreaFromSpeed(ch.v,a0,b,v.rho);
    const auto yl=cl*cl,yr=cr*cr;
    const bool equal=al.v==ar.v&&ql.v==qr.v;
    auto wave=[&](Dual area,Dual c,Dual y){
        if(ah==area.v&&!equal&&x.d!=y.d)throw Unavailable{};
        if(ah<=area.v)return c;
        auto result=shock_speed(x,y);
#ifndef HREATS_HLL_SIMD
        // The scalar reference uses the unfactored quotient. SIMD uses
        // the stable formula above for both the primal and its derivative.
        const double m=std::sqrt(ah*area.v/(ah-area.v)*
            (Artery::arterialPhi(ah,a0,b,v.rho)-Artery::arterialPhi(area.v,a0,b,v.rho)));
        result.v=m/area.v;
#endif
        return checked(result);
    };
    const auto sl=ul-wave(al,cl,yl),sr=ur+wave(ar,cr,yr);
    const auto fl=momentum(v,ql,al,face),fr=momentum(v,qr,ar,face);
    if((sl.v==0.&&sl.d!=0.)||(sr.v==0.&&sr.d!=0.))throw Unavailable{};
    if(sl.v>=0.)return {ql,fl};
    if(sr.v<0.)return {qr,fr};
    return {(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl),
            (sr*fl-sl*fr+sl*sr*(qr-ql))/(sr-sl)};
}
struct Direction {
    std::vector<double> area,flow,previous_area;double time=0.,limit=0.;
};
struct Step {
    std::vector<Dual> area,flow,al,ar,ql,qr,previous_area;
    std::array<Dual,2> out{}, endStress{};
    std::vector<Dual> old_area,old_flow,slope_area,slope_flow;
};
struct Boundary {
    Dual area,outflow; // positive OUT of vessel, either axial end
    bool filled=false;
};
inline Step predict_fields(const Artery& v,const std::vector<Dual>& area,
    const std::vector<Dual>& flow,Dual h,bool frozen=false){
    const auto n=static_cast<std::size_t>(v.M);
    if(area.size()!=n||flow.size()!=n)throw Unavailable{};
    Step s;for(auto* a:{&s.area,&s.flow,&s.al,&s.ar,&s.ql,&s.qr})a->resize(n);
    s.old_area=area;s.old_flow=flow;s.slope_area.resize(n);s.slope_flow.resize(n);
    auto& a=s.old_area;auto& q=s.old_flow;auto& da=s.slope_area;auto& dq=s.slope_flow;
    if(v.visco)s.previous_area=a; // native dataToOld copies pre-step area
    if(v.visco && v.visco->gradientEnds)
        for(int e=0;e<2;++e)
            s.endStress[e]=kelvin_voigt::gradientPressure<Dual>(a,q,v.A0,v.visco->Cv,v.dx,
                v.rho,e!=0,[](Dual x){return root(x);});
    auto limited=a;
    const bool balanced=v.isVein()||v.wellBalancedArtery;
    if(balanced)for(std::size_t i=0;i<n;++i)limited[i]=balanced_pressure(v,a[i],v.A0[i],v.beta[i]);
    if(v.cslReconstruction) {
        for(std::size_t i=0;i<n;++i) {
            const Dual wave=speed(v,a[i],v.A0[i],v.beta[i]);
            const Dual scale=balanced?a[i]/(v.rho*wave*wave):Dual(1.);
            const auto g=characteristic::differentiate(i,n,v.dx,q[i]/a[i],wave,scale,h/v.dx,
                [&](std::size_t k){return limited[k];},[&](std::size_t k){return q[k];},frozen);
            if(!frozen && !g.unique)throw Unavailable{};
            da[i]=g.field; dq[i]=g.flow;
            s.al[i]=limited[i]-.5*v.dx*da[i]; s.ar[i]=limited[i]+.5*v.dx*da[i];
            s.ql[i]=q[i]-.5*v.dx*dq[i]; s.qr[i]=q[i]+.5*v.dx*dq[i];
        }
    } else {
        reconstruct(limited,v.dx,s.al,s.ar,da,v.mcReconstruction,frozen);
        reconstruct(q,v.dx,s.ql,s.qr,dq,v.mcReconstruction,frozen);
    }
    for(std::size_t i=0;i<n;++i){
        const auto al=s.al[i],ar=s.ar[i],ql=s.ql[i],qr=s.qr[i];
        if(balanced){
            const auto left=balanced_area(v,al,v.A0Interface[i],v.betaInterface[i]),
                       right=balanced_area(v,ar,v.A0Interface[i+1],v.betaInterface[i+1]);
            const auto change_a=-.5*h/v.dx*(qr-ql);
            const auto change_q=-.5*h/v.dx*(qr*qr/right-ql*ql/left+a[i]/v.rho*(ar-al))
                              +.5*h*v.Cf*q[i]/a[i];
            for(auto v:{left+change_a,right+change_a,a[i]+change_a})
                if(v.v==0.&&v.d!=0.)throw Unavailable{};
            if((left+change_a).v>0.&&(right+change_a).v>0.&&(a[i]+change_a).v>0.){
                s.al[i]=left+change_a;s.ar[i]=right+change_a;
                s.ql[i]=ql+change_q;s.qr[i]=qr+change_q;
            }else{
                s.al[i]=balanced_area(v,limited[i],v.A0Interface[i],v.betaInterface[i]);
                s.ar[i]=balanced_area(v,limited[i],v.A0Interface[i+1],v.betaInterface[i+1]);
                s.ql[i]=q[i];s.qr[i]=q[i];
            }
            continue;
        }
        const auto fluxq=momentum(v,qr,ar,int(i+1))-momentum(v,ql,al,int(i));
        auto source=[&](Dual A,Dual Q,std::size_t j){
            return v.Cf*Q/A+A/v.rho*(v.dbetadxInterface[j]-
                (2./3.)*root(A)*v.dbetaDivideSqrtA0dxInterface[j]);
        };
        s.al[i]=al-.5*h/v.dx*(qr-ql);s.ar[i]=ar-.5*h/v.dx*(qr-ql);
        s.ql[i]=ql-.5*h/v.dx*fluxq+.5*h*source(al,ql,i);
        s.qr[i]=qr-.5*h/v.dx*fluxq+.5*h*source(ar,qr,i+1);
        if(!(s.al[i].v>0.&&s.ar[i].v>0.))throw Unavailable{};
    }
    return s;
}
inline Step predict(const Artery& v,const Direction& d,Dual h){
    const auto n=static_cast<std::size_t>(v.M);
    std::vector<Dual> a(n),q(n);
    for(std::size_t i=0;i<n;++i){a[i]={v.Aold[i],d.area[i]};q[i]={v.Qold[i],d.flow[i]};}
    return predict_fields(v,a,q,h);
}
inline Boundary pressure_boundary(const Artery& v,const Step& s,int k,Dual p){
    const int face=k?v.M:0,cell=k?v.M-1:0;const double sign=k?1.:-1.;
    const auto ai=k?s.ar[cell]:s.al[cell],qi=k?s.qr[cell]:s.ql[cell];
    Dual ab;
    p=p-s.endStress[k];
    if(v.isVein())ab=balanced_area(v,p-v.Pext[cell],v.A0Interface[face],v.betaInterface[face]);
    else{
        const double ratio=(p.v-v.Pext[cell]-v.Pdiastole)/v.betaInterface[face]+1.;
        if(!(ratio>0.))throw Unavailable{};
        const double area=std::pow(ratio,2)*v.A0Interface[face];
        if(!(area>0.))throw Unavailable{};
        const auto c=speed(v,Dual{area},v.A0Interface[face],v.betaInterface[face]);
        ab=checked({area,p.d*area/(v.rho*c.v*c.v)});
    }
    return {ab,ab*(sign*qi/ai+invariant(v,ai,face)-invariant(v,ab,face)),true};
}
inline void finish(const Artery& v,Step& s,Dual h,const std::array<Boundary,2>& boundary){
    const auto n=s.old_area.size();
    const auto& a=s.old_area;const auto& q=s.old_flow;
    const auto& da=s.slope_area;const auto& dq=s.slope_flow;
    std::vector<Dual> fa(n+1),fq(n+1);
    for(std::size_t i=1;i<n;++i){
        const auto f=hll(v,s.ar[i-1],s.qr[i-1],s.al[i],s.ql[i],int(i));
        fa[i]=f[0];fq[i]=f[1];
    }
    for(int k=0;k<2;++k){
        const int face=k?v.M:0;const double sign=k?1.:-1.;
        const auto& b=boundary[k];
        if(!b.filled||!(b.area.v>0.))throw Unavailable{};
        s.out[k]=b.outflow;fa[face]=sign*b.outflow;
        fq[face]=momentum(v,fa[face],b.area,face);
    }
    for(std::size_t i=0;i<n;++i){
        if(v.isVein()||v.wellBalancedArtery){
            const auto am=.5*(s.al[i]+s.ar[i]),qm=.5*(s.ql[i]+s.qr[i]);
            Dual geometry;
            if(v.A0Interface[i]!=v.A0Interface[i+1]||v.betaInterface[i]!=v.betaInterface[i+1]){
                const auto pm=.5*(balanced_pressure(v,s.al[i],v.A0Interface[i],v.betaInterface[i])+
                    balanced_pressure(v,s.ar[i],v.A0Interface[i+1],v.betaInterface[i+1]));
                auto equilibrium=[&](std::size_t j){
                    return phi(v,balanced_area(v,pm,v.A0Interface[j],v.betaInterface[j]),
                        v.A0Interface[j],v.betaInterface[j]);
                };
                geometry=equilibrium(i+1)-equilibrium(i);
            }
            s.area[i]=a[i]-h*(fa[i+1]-fa[i])/v.dx;
            s.flow[i]=q[i]+h*((geometry-(fq[i+1]-fq[i]))/v.dx+v.Cf*qm/am);
            continue;
        }
        const auto c=speed(v,a[i],v.A0[i],v.beta[i]),u=q[i]/a[i];
        const auto as=a[i]-.5*h*dq[i];
        const auto qs=q[i]+.5*h*(-(-u*u+c*c)*da[i]-2*u*dq[i]+v.Cf*u+
            a[i]/v.rho*(v.dbetadx[i]-root(a[i])*v.dbetaDivideSqrtA0dx[i]));
        s.area[i]=a[i]-h*(fa[i+1]-fa[i])/v.dx;
        s.flow[i]=q[i]+h*(-(fq[i+1]-fq[i])/v.dx+v.Cf*qs/as+
            as/v.rho*(v.dbetadx[i]-(2./3.)*root(as)*v.dbetaDivideSqrtA0dx[i]));
    }
    if(v.visco && v.visco->kelvinVoigt){
        std::vector<Dual> weight(n);
        if(v.visco->gradientEnds)
            kelvin_voigt::applyEndPressure<Dual>(s.area,s.flow,v.dx,v.rho,h,s.endStress[0],s.endStress[1]);
        kelvin_voigt::diffuse<Dual>(s.area,s.flow,v.A0,v.visco->Cv,v.dx,h,weight,
                                    [](Dual x){return root(x);});
    }else if(v.visco){
        // Native Crank-Nicolson diffusion: differentiate matrix and RHS
        // including the state-dependent substep length. Cv is fixed material.
        if(n<2||v.visco->Cv.size()!=n)throw Unavailable{};
        std::vector<Dual> lower(n),diagonal(n),upper(n),rhs(n);
        for(std::size_t i=0;i<n;++i){
            const auto coefficient=h*v.visco->Cv[i]/2./v.dx/v.dx;
            if(i==0){
                diagonal[i]=1.+coefficient;upper[i]=-coefficient;
                rhs[i]=(1.-coefficient)*s.flow[i]+coefficient*s.flow[i+1];
            }else if(i+1==n){
                lower[i]=-coefficient;diagonal[i]=1.+coefficient;
                rhs[i]=coefficient*s.flow[i-1]+(1.-coefficient)*s.flow[i];
            }else{
                lower[i]=-coefficient;diagonal[i]=1.+2.*coefficient;upper[i]=-coefficient;
                rhs[i]=coefficient*s.flow[i-1]+(1.-2.*coefficient)*s.flow[i]+coefficient*s.flow[i+1];
            }
        }
        for(std::size_t i=1;i<n;++i){
            const auto f=lower[i]/diagonal[i-1];
            diagonal[i]=diagonal[i]-f*upper[i-1];rhs[i]=rhs[i]-f*rhs[i-1];
        }
        rhs[n-1]=rhs[n-1]/diagonal[n-1];
        for(std::size_t i=n-1;i-->0;)rhs[i]=(rhs[i]-upper[i]*rhs[i+1])/diagonal[i];
        s.flow.swap(rhs);
    }
}
// Legacy single-vessel shadow is the same split predictor/flux update.
inline Step advance(const Artery& v,const Direction& d,Dual h,const std::array<Dual,2>& p){
    auto s=predict(v,d,h);
    std::array<Boundary,2> b{pressure_boundary(v,s,0,p[0]),pressure_boundary(v,s,1,p[1])};
    finish(v,s,h,b);return s;
}
inline bool close(double x,double y,double atol){
    return std::isfinite(x)&&std::isfinite(y)&&std::abs(x-y)<=atol+2e-8*std::max(std::abs(x),std::abs(y));
}
inline void accept(const Artery& v,const Step& s,Direction& d){
    for(std::size_t i=0;i<s.area.size();++i){
        if(!close(v.Aold[i],s.area[i].v,1e-15)||!close(v.Qold[i],s.flow[i].v,1e-13)||
           !close(v.cellAl_hat[i],s.al[i].v,1e-15)||!close(v.cellAr_hat[i],s.ar[i].v,1e-15)||
           !close(v.cellQl_hat[i],s.ql[i].v,1e-13)||!close(v.cellQr_hat[i],s.qr[i].v,1e-13))
            throw Unavailable{};
        if(v.visco){
            if(s.previous_area.size()!=s.area.size()||d.previous_area.size()!=s.area.size()||
               !close(v.visco->previousArea[i],s.previous_area[i].v,1e-15))throw Unavailable{};
            d.previous_area[i]=s.previous_area[i].d;
        }
        d.area[i]=s.area[i].d;d.flow[i]=s.flow[i].d;
    }
}
inline double limit_direction(const Artery& v,const Direction& d,double limit){
    bool found=false;double slope=0.;
    for(std::size_t i=0;i<d.area.size();++i){
        const double u=v.Qold[i]/v.Aold[i],c=v.getWaveSpeed(v.Aold[i],v.A0[i],v.beta[i],v.rho);
        if(std::abs(u)+c!=v.maxCharacteristicSpeed)continue;
        const double du=(d.flow[i]-u*d.area[i])/v.Aold[i];
        if(u==0.&&du!=0.)throw Unavailable{};
        const double dc=v.isVein()?vein::dcda(v.Aold[i],v.A0[i],v.beta[i],v.rho):.25*c/v.Aold[i];
        const double ds=(u<0.?-du:du)+dc*d.area[i];
        if(found&&ds!=slope)throw Unavailable{};
        slope=ds;found=true;
    }
    if(!found)throw Unavailable{};
    const double value=-limit*slope/v.maxCharacteristicSpeed;
    if(!std::isfinite(value))throw Unavailable{};
    return value;
}
} // namespace eon::cardio1d::arterial_tangent
