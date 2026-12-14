#pragma once
#include "PortTangent.hpp"
#include "StenosisCoupling.hpp"
#include "JunctionAudit.hpp"
#include <array>
#include <span>

namespace eon::cardio1d {
// Reuse actual solved native boundary states, not an independently chosen root.
// Fixed vessel material, pressure offset and resistance. All flow is outward
// from each vessel into the node until converted to the axial flux.
struct JunctionDirectionInput {
    End end;
    FaceDirection interior;
    FaceMaterial material;
    double wallOffset,resistance;
    PortSample sample;
};
struct JunctionDirection {
    std::array<PortDirection,4> faces{};
    std::size_t count=0;
    double dHead=0.;
};
namespace junction_tangent_detail {
inline double outgoing(const JunctionDirectionInput& f) {
    const port_tangent_detail::Law law{f.material,f.wallOffset};
    const auto x=f.interior;const double s=axialSign(f.end),ui=s*x.flow/x.area,ci=law.speed(x.area);
    return (s*x.dFlow+(ci-ui)*x.dArea)/x.area;
}
inline PortDirection direction(const JunctionDirectionInput& f,double dq){
    return linearizePortSample(f.end,Control::outflow,f.sample.outflow,dq,f.interior,f.material,f.wallOffset,f.sample);
}
inline void validate(const JunctionDirectionInput& f){
    if(!std::isfinite(f.resistance)||f.resistance<0.)throw std::invalid_argument("invalid junction resistance");
    (void)direction(f,0.); // verify native sample and sonic margin
}
inline double head(const JunctionDirectionInput& f){
    const double u=f.sample.outflow/f.sample.area;
    return (f.sample.pressure-f.resistance*f.sample.outflow)/f.material.rho+.5*u*u;
}
}
inline JunctionDirection linearizeJunctionSample(std::span<const JunctionDirectionInput> faces){
    using namespace junction_tangent_detail;
    if(faces.size()<2||faces.size()>4)throw std::invalid_argument("unsupported junction degree");
    std::array<double,4> adm{},b{};
    std::array<JunctionFace,4> audit{};
    long double weighted=0.,weights=0.;
    for(std::size_t j=0;j<faces.size();++j){
        const auto& f=faces[j];validate(f);
        const auto p=f.sample;const auto m=f.material;
        const port_tangent_detail::Law law{m,f.wallOffset};
        const double u=p.outflow/p.area,ui=axialSign(f.end)*f.interior.flow/f.interior.area;
        const double D=p.waveSpeed/p.area+f.resistance/m.rho;
        adm[j]=1./D;b[j]=(p.waveSpeed+u)*outgoing(f);
        if(!std::isfinite(adm[j])||adm[j]<=0.||!std::isfinite(b[j]))throw std::runtime_error("invalid junction tangent admittance");
        weighted+=static_cast<long double>(adm[j])*b[j];weights+=adm[j];
        audit[j]={p.area,p.outflow,p.waveSpeed,u+law.invariant(p.area),ui+law.invariant(f.interior.area),head(f)};
    }
    // Only converged algebraic roots qualify for implicit differentiation.
    auditJunction(std::span<const JunctionFace>(audit.data(),faces.size()),{1e-10,1e-18,1e-10,1e-9});
    JunctionDirection out;out.count=faces.size();out.dHead=static_cast<double>(weighted/weights);
    if(!std::isfinite(out.dHead))throw std::runtime_error("nonfinite junction head direction");
    // adm_j*(b_j-dHead) loses the small differential flow when nearly
    // equal b_j share a much larger common head direction. Eliminate the
    // head before rounding instead: dq_j=sum_k adm_j*adm_k*(b_j-b_k)/sum(adm).
    // Each pair contributes equal and opposite flow, including an exact
    // zero for common-mode directions. No conservation tolerance is relaxed.
    std::array<long double,4> flow{};
    for(std::size_t j=0;j<faces.size();++j)for(std::size_t k=j+1;k<faces.size();++k){
        const long double exchange=(static_cast<long double>(adm[j])/weights)*adm[k]*
            (static_cast<long double>(b[j])-b[k]);
        flow[j]+=exchange;flow[k]-=exchange;
    }
    long double mass=0.,scale=0.;
    for(std::size_t j=0;j<faces.size();++j){
        const double dq=static_cast<double>(flow[j]);
        out.faces[j]=direction(faces[j],dq);mass+=dq;scale+=std::abs(dq);
    }
    if(!std::isfinite(mass)||!std::isfinite(scale)||std::abs(mass)>1e-24L+1e-12L*scale)
        throw std::runtime_error("junction tangent mass balance failed");
    return out;
}

// Separate local BE stenosis direction. This is NOT part of the stateless
// network JVP; the previous accepted stenosis flow must be supplied explicitly.
// Coefficients, density and step duration are fixed.
struct StenosisDirection {PortDirection upstream,downstream;double dFlow;};
inline StenosisDirection linearizeStenosisSample(const StenosisLaw& law,
    const StenosisSample& solved,JunctionDirectionInput upstream,
    JunctionDirectionInput downstream,double dPreviousFlow){
    using namespace junction_tangent_detail;
    law.validate();
    if(upstream.end!=End::outlet||downstream.end!=End::inlet||
       upstream.material.kind!=WallKind::artery||downstream.material.kind!=WallKind::artery||
       upstream.material.rho!=downstream.material.rho||upstream.resistance!=0.||downstream.resistance!=0.||
       !std::isfinite(dPreviousFlow)||!std::isfinite(solved.dt)||solved.dt<=0.||
       !std::isfinite(solved.flow)||!std::isfinite(solved.previousFlow))
        throw std::invalid_argument("invalid stenosis tangent input");
    upstream.sample=solved.upstream;downstream.sample=solved.downstream;
    validate(upstream);validate(downstream);
    const double rho=upstream.material.rho,q=solved.flow;
    const auto a=solved.upstream,b=solved.downstream;
    if(a.outflow!=q||b.outflow!=-q)throw std::runtime_error("inconsistent stenosis flow");
    const double inertia=law.inertial/solved.dt;
    const double drop=(a.pressure-b.pressure)+.5*rho*(std::pow(q/a.area,2)-std::pow(q/b.area,2));
    const double loss=law.linear*q+law.quadratic*q*std::abs(q),history=inertia*(q-solved.previousFlow);
    const double residual=drop-loss-history;
    const double D=rho*(a.waveSpeed/a.area+b.waveSpeed/b.area)+law.linear+2.*law.quadratic*std::abs(q)+inertia;
    if(!std::isfinite(residual)||std::abs(residual)>1e-7+1e-10*std::max({std::abs(drop),std::abs(loss),std::abs(history)})||
       !std::isfinite(D)||D<=0.)throw std::runtime_error("unqualified stenosis tangent root");
    const double dq=(rho*((a.waveSpeed+q/a.area)*outgoing(upstream)-
        (b.waveSpeed-q/b.area)*outgoing(downstream))+inertia*dPreviousFlow)/D;
    if(!std::isfinite(dq))throw std::runtime_error("nonfinite stenosis direction");
    return {direction(upstream,dq),direction(downstream,-dq),dq};
}
} // namespace eon::cardio1d
