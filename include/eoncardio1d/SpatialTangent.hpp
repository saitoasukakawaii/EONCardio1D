#pragma once
#include "VeinLaw.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d {
// Local fixed-material directional derivatives in SI. The incoming face
// directions are supplied by the caller, not differentiated reconstruction.
enum class WallKind { artery, vein };
struct FaceMaterial { double a0,beta,rho; WallKind kind=WallKind::artery; };
struct FaceDirection { double area,flow,dArea,dFlow; };
struct FluxDirection {
    double area,momentum,dArea,dMomentum;
    bool smooth; // false near a wave-bound selection change; not a linear JVP guarantee
    bool frozenWaveSpeeds=false;
};
struct SourceDirection { double value,derivative; };
namespace spatial_detail {
struct Jet {
    double v,d;
    Jet(double value=0.,double direction=0.):v(value),d(direction){}
};
inline Jet operator+(Jet a,Jet b){return {a.v+b.v,a.d+b.d};}
inline Jet operator-(Jet a,Jet b){return {a.v-b.v,a.d-b.d};}
inline Jet operator*(Jet a,Jet b){return {a.v*b.v,a.d*b.v+a.v*b.d};}
inline Jet operator/(Jet a,Jet b){const double x=a.v/b.v;return {x,(a.d-x*b.d)/b.v};}
inline Jet root(Jet a){const double r=std::sqrt(a.v);return {r,a.d/(2*r)};}
inline bool finite(Jet a){return std::isfinite(a.v)&&std::isfinite(a.d);}
inline void validate(FaceDirection s){
    if(!std::isfinite(s.area)||s.area<=0.||!std::isfinite(s.flow)||
       !std::isfinite(s.dArea)||!std::isfinite(s.dFlow))
        throw std::invalid_argument("invalid spatial tangent state/direction");
}
inline void validate(FaceMaterial m){
    if(!std::isfinite(m.a0)||m.a0<=0.||!std::isfinite(m.beta)||m.beta<=0.||
       !std::isfinite(m.rho)||m.rho<=0.||(m.kind!=WallKind::artery&&m.kind!=WallKind::vein))
        throw std::invalid_argument("invalid spatial tangent material");
}
struct WallPoint { Jet speed,phi,pressure; };
inline WallPoint wall(Jet a,FaceMaterial m){
    WallPoint w;
    if(m.kind==WallKind::vein){
        const double c=vein::speed(a.v,m.a0,m.beta,m.rho);
        w={{c,vein::dcda(a.v,m.a0,m.beta,m.rho)*a.d},
           {vein::phi(a.v,m.a0,m.beta,m.rho),c*c*a.d},
           {vein::pressure(a.v,m.a0,m.beta),vein::dpda(a.v,m.a0,m.beta)*a.d}};
    }else{
        const Jet ratio=root(a/m.a0);
        const Jet c=root(m.beta*ratio/2./m.rho);
        w={c,m.beta*a*root(a)/3./m.rho/std::sqrt(m.a0),m.beta*(ratio-1.)};
    }
    if(!finite(w.speed)||w.speed.v<=0.||!finite(w.phi)||!finite(w.pressure))
        throw std::runtime_error("nonfinite wall tangent");
    return w;
}
// Keep the actual primal branch away from exact ties. At an exact tie,
// choose the forward directional branch and explicitly mark non-smoothness.
// The conservative guard also marks near ties where floating point may
// select a different but algebraically equivalent shock-speed expression.
inline bool greater(Jet a,Jet b,bool& smooth){
    if(!finite(a)||!finite(b))throw std::runtime_error("nonfinite branch selector");
    const double scale=std::max({std::abs(a.v),std::abs(b.v),std::numeric_limits<double>::min()});
    if(std::abs(a.v-b.v)<=64.*std::numeric_limits<double>::epsilon()*scale)smooth=false;
    return a.v==b.v?a.d>b.d:a.v>b.v;
}
// Algebraic factorization already used by native HllFlux.h. It removes
// cancellation from the shock divided difference as Ah approaches A.
inline Jet shock(Jet x,Jet y){return (x/y)*root((2./3.)*(x+y*(y/(x+y))));}
inline Jet equilibriumPhi(Jet p,FaceMaterial m){
    const double ratio=m.kind==WallKind::vein?vein::ratioFromPressure(p.v/m.beta):
        1.+p.v/m.beta;
    if(!std::isfinite(ratio)||ratio<=0.)throw std::runtime_error("invalid equilibrium wall branch");
    const double a=m.a0*(m.kind==WallKind::vein?ratio:ratio*ratio);
    if(!std::isfinite(a)||a<=0.)throw std::runtime_error("invalid equilibrium area");
    // dPhi/dp=(dPhi/dA)/(dp/dA)=A/rho. Avoid differentiating iterations
    // of the numerical inverse; this is the derivative of the wall law.
    return {wall(Jet(a),m).phi.v,(a/m.rho)*p.d};
}
inline SourceDirection source(Jet j){
    if(!finite(j))throw std::runtime_error("nonfinite momentum source tangent");
    return {j.v,j.d};
}
} // namespace spatial_detail

// Subcritical reconstructed states only, as required by MONO-01/02.
// HLL middle flux: derivatives include wave-speed and shock branches.
// No limiter, geometry or material directions are included in this API.
inline FluxDirection hllFaceDirection(FaceDirection left,FaceDirection right,FaceMaterial m){
    using namespace spatial_detail;
    validate(left);validate(right);validate(m);
    const Jet al(left.area,left.dArea),ar(right.area,right.dArea);
    const Jet ql(left.flow,left.dFlow),qr(right.flow,right.dFlow);
    const auto l=wall(al,m),r=wall(ar,m);
    const Jet ul=ql/al,ur=qr/ar,cl=l.speed,cr=r.speed;
    if(!finite(ul)||!finite(ur)||!(std::abs(ul.v)<cl.v)||!(std::abs(ur.v)<cr.v))
        throw std::runtime_error("HLL tangent requires subcritical face states");
    bool smooth=true;
    Jet sl,sr;
    if(m.kind==WallKind::vein){
        const Jet lmin=ul-cl,rmin=ur-cr,lmax=ul+cl,rmax=ur+cr;
        sl=greater(lmin,rmin,smooth)?rmin:lmin;
        sr=greater(lmax,rmax,smooth)?lmax:rmax;
    }else{
        const Jet ch=.5*(cl+cr)-.125*(ur-ul),x=ch*ch,yl=cl*cl,yr=cr*cr;
        sl=ul-(greater(x,yl,smooth)?shock(x,yl):cl);
        sr=ur+(greater(x,yr,smooth)?shock(x,yr):cr);
    }
    if(!finite(sl)||!finite(sr)||!(sl.v<0.)||!(sr.v>0.))
        throw std::runtime_error("invalid subcritical HLL wave bounds");
    // At identical states F_L=F_R and U_R-U_L=0. The HLL flux then
    // equals F_L for every admissible pair of wave bounds. Its partials
    // with respect to both speeds vanish, even at a selector tie.
    // Freeze only their derivatives to keep the flux JVP linear.
    // Also allow a roundoff-sized flow jump on the characteristic
    // scale A*c. This is a fixed linear approximation, so preserve the
    // original smoothness flag for directional diagnostics.
    const double flowTolerance=64.*std::numeric_limits<double>::epsilon()*al.v*cl.v;
    const bool freeze=!smooth && al.v==ar.v && std::abs(ql.v-qr.v)<=flowTolerance;
    if(freeze){
        sl.d=sr.d=0.;
    }
    const Jet fl=ql*ul+l.phi,fr=qr*ur+r.phi;
    const Jet fa=(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl);
    const Jet fq=(sr*fl-sl*fr+sl*sr*(qr-ql))/(sr-sl);
    if(!finite(fa)||!finite(fq))throw std::runtime_error("nonfinite HLL tangent");
    return {fa.v,fq.v,fa.d,fq.d,smooth,freeze};
}
// Native non-well-balanced arterial source at zero Hancock predictor dt.
inline SourceDirection arterialSourceDirection(FaceDirection cell,double rho,double cf,
    double dBetaDx,double dBetaOverSqrtA0Dx){
    using namespace spatial_detail;
    validate(cell);
    if(!std::isfinite(rho)||rho<=0.||!std::isfinite(cf)||!std::isfinite(dBetaDx)||
       !std::isfinite(dBetaOverSqrtA0Dx))throw std::invalid_argument("invalid arterial source material");
    const Jet a(cell.area,cell.dArea),q(cell.flow,cell.dFlow);
    return source(cf*q/a+a/rho*(dBetaDx-(2./3.)*root(a)*dBetaOverSqrtA0Dx));
}
// Native well-balanced arterial / collapsible venous pressure-equilibrium
// geometry source plus friction. Input areas/flows are reconstructed faces.
inline SourceDirection balancedSourceDirection(FaceDirection left,FaceDirection right,
    FaceMaterial ml,FaceMaterial mr,double cf,double dx){
    using namespace spatial_detail;
    validate(left);validate(right);validate(ml);validate(mr);
    if(ml.rho!=mr.rho||ml.kind!=mr.kind||!std::isfinite(cf)||!std::isfinite(dx)||dx<=0.)
        throw std::invalid_argument("invalid balanced source material/spacing");
    const Jet al(left.area,left.dArea),ar(right.area,right.dArea);
    const Jet ql(left.flow,left.dFlow),qr(right.flow,right.dFlow);
    Jet geometry;
    if(ml.a0!=mr.a0||ml.beta!=mr.beta){
        const Jet pm=.5*(wall(al,ml).pressure+wall(ar,mr).pressure);
        geometry=equilibriumPhi(pm,mr)-equilibriumPhi(pm,ml);
    }
    return source(geometry/dx+cf*(.5*(ql+qr))/(.5*(al+ar)));
}
} // namespace eon::cardio1d
