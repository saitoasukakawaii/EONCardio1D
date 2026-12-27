#pragma once
#include "SpatialTangent.hpp"
#include "CharacteristicTangent.hpp"
#include "limiters.h"
#include <span>

namespace eon::cardio1d {
// Native spatial MUSCL at Hancock predictor dt=0, fixed geometry/material.
// smooth=false flags a branch boundary. directional=false means even the
// returned active-branch direction must NOT be used as a derivative.
enum class ReconstructionKind { legacy, mc, characteristic_csl };
struct ScalarDirection { double value=0.,derivative=0.; };
struct LimitedSlopeDirection {
    ScalarDirection left,right,center;
    bool smooth=true,directional=true;
};
struct ReconstructedCellDirection {
    FaceDirection left,right;
    ScalarDirection limitedGradient,flowGradient;
    bool smooth=true,directional=true;
    bool krylovLinear=true;
};
namespace reconstruction_detail {
using spatial_detail::Jet;
using spatial_detail::finite;
inline Jet jet(ScalarDirection x){return {x.value,x.derivative};}
inline ScalarDirection scalar(Jet x){
    if(!finite(x))throw std::runtime_error("nonfinite reconstruction direction");
    return {x.v,x.d};
}
inline bool near(double a,double b,double scale){
    return std::abs(a-b)<=64.*std::numeric_limits<double>::epsilon()*scale;
}
inline bool positive(Jet a){return a.v>0.||(a.v==0.&&a.d>0.);}
inline bool negative(Jet a){return a.v<0.||(a.v==0.&&a.d<0.);}
inline Jet chooseMin(Jet a,Jet b,bool& smooth){return spatial_detail::greater(a,b,smooth)?b:a;}
inline Jet chooseMax(Jet a,Jet b,bool& smooth){return spatial_detail::greater(a,b,smooth)?a:b;}
inline Jet superbeeDirection(Jet r,bool& smooth){
    if(!finite(r))throw std::runtime_error("nonfinite limiter ratio");
    for(double bound:{0.,.5,1.})if(near(r.v,bound,std::max({1.,std::abs(r.v),std::abs(bound)})))smooth=false;
    const auto le=[&](double b){return r.v<b||(r.v==b&&r.d<=0.);};
    Jet p;
    if(le(0.))p=Jet{};
    else if(le(.5))p=2.*r;
    else if(le(1.))p=Jet(1.);
    else p=chooseMin(chooseMin(r,Jet(2.),smooth),2./(1.-kappaMUSCL+(1.+kappaMUSCL)*r),smooth);
    // Preserve the exact native primal even at a rounded branch tie.
    return {superbee(r.v),p.d};
}
inline Jet limitedValue(FaceDirection x,FaceMaterial m,bool pressure){
    if(!pressure)return {x.area,x.dArea};
    if(m.kind==WallKind::vein)return {vein::pressure(x.area,m.a0,m.beta),vein::dpda(x.area,m.a0,m.beta)*x.dArea};
    return {m.beta*(std::sqrt(x.area/m.a0)-1.),m.beta/(2.*std::sqrt(x.area*m.a0))*x.dArea};
}
inline Jet areaFromLimited(Jet x,FaceMaterial m,bool pressure){
    if(!pressure)return x;
    const double r=m.kind==WallKind::vein?vein::ratioFromPressure(x.v/m.beta):1.+x.v/m.beta;
    if(!std::isfinite(r)||r<=0.)throw std::runtime_error("reconstruction left invertible wall branch");
    const double a=m.kind==WallKind::vein?m.a0*r:m.a0*r*r;
    if(!std::isfinite(a)||a<=0.)throw std::runtime_error("invalid reconstructed area");
    const double dp=m.kind==WallKind::vein?vein::dpda(a,m.a0,m.beta):m.beta/(2.*std::sqrt(a*m.a0));
    if(!std::isfinite(dp)||dp<=0.)throw std::runtime_error("invalid wall inverse derivative");
    return {a,x.d/dp};
}
inline FaceDirection face(Jet a,Jet q,FaceMaterial m){
    FaceDirection x{a.v,q.v,a.d,q.d};spatial_detail::validate(x);
    const double c=spatial_detail::wall(a,m).speed.v;
    if(!(std::abs(q.v/a.v)<c))throw std::runtime_error("reconstruction requires subcritical faces");
    return x;
}
} // namespace reconstruction_detail

// dL,dR are adjacent differences, not gradients. Fixed endpoint flags are
// valid only for identically zero differences prescribed by the native mesh.
inline LimitedSlopeDirection limitedSlopeDirection(ScalarDirection dL,ScalarDirection dR,
    double dx,ReconstructionKind kind,bool leftFixed=false,bool rightFixed=false){
    using namespace reconstruction_detail;
    const Jet l=jet(dL),r=jet(dR);
    if(!finite(l)||!finite(r)||!std::isfinite(dx)||dx<=0.||
       (kind!=ReconstructionKind::legacy&&kind!=ReconstructionKind::mc)||
       (leftFixed&&(l.v!=0.||l.d!=0.))||(rightFixed&&(r.v!=0.||r.d!=0.)))
        throw std::invalid_argument("invalid limiter differences, spacing or endpoint");
    if(leftFixed||(rightFixed&&kind==ReconstructionKind::mc))return {};
    LimitedSlopeDirection result;
    auto& smooth=result.smooth;
    const double scale=std::max({std::abs(l.v),std::abs(r.v),1e-22});
    if(kind==ReconstructionKind::mc){
        if(near(l.v,0.,scale)||near(r.v,0.,scale))smooth=false;
        Jet s;
        if(positive(l)&&positive(r))s=chooseMin(chooseMin(2.*l,.5*(l+r),smooth),2.*r,smooth);
        else if(negative(l)&&negative(r))s=chooseMax(chooseMax(2.*l,.5*(l+r),smooth),2.*r,smooth);
        const auto v=scalar(Jet(mcIncrement(l.v,r.v),s.d)/dx);
        result.left=result.right=result.center=v;
        return result;
    }
    constexpr double cutoff=1e-22;
    if(!rightFixed&&near(std::abs(r.v),cutoff,std::max(std::abs(r.v),cutoff))){
        // The legacy ratio fallback may be discontinuous at this switch.
        smooth=false;result.directional=false;
    }
    Jet phi;
    if(std::abs(r.v)<cutoff){
        const double nativeRatio=l.v>0.?double(INT_MAX):-double(INT_MAX);
        phi=Jet(superbee(nativeRatio));
        if(near(l.v,0.,scale))smooth=false;
        if(l.v==0.){
            if(r.v!=0.)result.directional=false; // sign jump with nonzero stencil
            else if(l.d>0.)phi=Jet(superbee(double(INT_MAX))); // continuous zero stencil
        }
    }else phi=superbeeDirection(l/r,smooth);
    Jet sl=.5*phi*((1.+kappaMUSCL)*l+(1.-kappaMUSCL)*r)/dx;
    Jet sr=.5*phi*((1.-kappaMUSCL)*l+(1.+kappaMUSCL)*r)/dx;
    Jet sc=.5*phi*(l+r)/dx;
    result.left=scalar(sl);result.right=scalar(sr);result.center=scalar(sc);
    return result;
}

// All arrays refer to a single vessel in axial order. The caller owns output
// scratch and must discard it on exception. No allocation or state mutation.
inline void reconstructCellDirections(std::span<const FaceDirection> cells,
    std::span<const FaceMaterial> material,std::span<const FaceMaterial> faces,
    double dx,ReconstructionKind kind,bool pressureBalanced,
    std::span<ReconstructedCellDirection> output,bool selectNewtonMC=false){
    using namespace reconstruction_detail;
    const auto n=cells.size();
    if(!n||n==std::numeric_limits<std::size_t>::max()||material.size()!=n||faces.size()!=n+1||output.size()!=n||
       !std::isfinite(dx)||dx<=0.||(kind!=ReconstructionKind::legacy&&kind!=ReconstructionKind::mc&&
                                    kind!=ReconstructionKind::characteristic_csl))
        throw std::invalid_argument("invalid reconstruction layout");
    const auto wallKind=material.front().kind;const double rho=material.front().rho;
    if(wallKind==WallKind::vein&&!pressureBalanced)throw std::invalid_argument("venous reconstruction requires pressure limiting");
    const auto checkMaterial=[&](FaceMaterial m){spatial_detail::validate(m);if(m.kind!=wallKind||m.rho!=rho)throw std::invalid_argument("mixed vessel material kind or density");};
    for(const auto& m:faces)checkMaterial(m);
    for(std::size_t j=0;j<n;++j){
        checkMaterial(material[j]);face({cells[j].area,cells[j].dArea},{cells[j].flow,cells[j].dFlow},material[j]);
    }
    const auto field=[&](std::size_t j){return limitedValue(cells[j],material[j],pressureBalanced);};
    const auto flow=[&](std::size_t j){return Jet(cells[j].flow,cells[j].dFlow);};
    for(std::size_t j=0;j<n;++j){
        const bool first=j==0,last=j+1==n;
        const Jet a=field(j),q=flow(j);
        if (kind==ReconstructionKind::characteristic_csl) {
            const Jet area(cells[j].area,cells[j].dArea);
            const Jet wave=spatial_detail::wall(area,material[j]).speed;
            const Jet scale=pressureBalanced?area/(rho*wave*wave):Jet(1.);
            const auto s=characteristic::differentiate(j,n,dx,q/area,wave,scale,Jet(0.),
                                                        field,flow,selectNewtonMC);
            output[j]={face(areaFromLimited(a-.5*dx*s.field,faces[j],pressureBalanced),
                            q-.5*dx*s.flow,faces[j]),
                       face(areaFromLimited(a+.5*dx*s.field,faces[j+1],pressureBalanced),
                            q+.5*dx*s.flow,faces[j+1]),
                       scalar(s.field),scalar(s.flow),s.smooth,
                       s.smooth||!selectNewtonMC,s.smooth||selectNewtonMC};
            continue;
        }
        bool frozen=false;
        const auto slope=[&](auto get,Jet x){
            const Jet l=first?Jet{}:x-get(j-1),r=last?Jet{}:get(j+1)-x;
            // MC is zero if either difference vanishes. Select the
            // derivative from the opposite-sign region for every Krylov
            // vector at this base point. Preserve the primal slope.
            if(selectNewtonMC&&kind==ReconstructionKind::mc&&!first&&!last&&
               (l.v==0.||r.v==0.)){
                frozen=true;
                return LimitedSlopeDirection{};
            }
            // At a nonzero MC kink, choose the centered branch from
            // either orientation. Match the native arithmetic exactly.
            // Near ties and ties between inactive candidates stay guarded.
            if(selectNewtonMC&&kind==ReconstructionKind::mc&&!first&&!last&&
               ((l.v>0.&&r.v>0.)||(l.v<0.&&r.v<0.))){
                const Jet center=.5*(l+r);
                if((center.v==2.*l.v||center.v==2.*r.v)&&
                   center.v==mcIncrement(l.v,r.v)&&std::isfinite(center.v)){
                    frozen=true;
                    const auto gradient=scalar(center/dx);
                    return LimitedSlopeDirection{gradient,gradient,gradient};
                }
            }
            return limitedSlopeDirection(scalar(l),scalar(r),dx,kind,first,last);
        };
        const auto sa=slope(field,a),sq=slope(flow,q);
        output[j]={face(areaFromLimited(a-.5*dx*jet(sa.left),faces[j],pressureBalanced),q-.5*dx*jet(sq.left),faces[j]),
                   face(areaFromLimited(a+.5*dx*jet(sa.right),faces[j+1],pressureBalanced),q+.5*dx*jet(sq.right),faces[j+1]),
                   sa.center,sq.center,!frozen&&sa.smooth&&sq.smooth,
                   !frozen&&sa.directional&&sq.directional,sa.smooth&&sq.smooth};
    }
}
} // namespace eon::cardio1d
