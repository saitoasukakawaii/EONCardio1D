#pragma once
#include "PortTangent.hpp"

namespace eon::cardio1d {
// MONO-04b. All quantities in SI. The wall pressure offset is fixed.
// For impedance: p = value + impedance * Q_out.
// For absorbing: value is the zero-flow reference pressure (not wall offset).
struct TerminalCommandDirection {
    Control control;
    double value, dValue;
    double impedance=0., dImpedance=0.;
};

namespace terminal_port_detail {
inline void validate(End end,TerminalCommandDirection cmd,FaceDirection x,
                     FaceMaterial m,double offset){
    spatial_detail::validate(x);spatial_detail::validate(m);
    if((end!=End::inlet&&end!=End::outlet)||
       (cmd.control!=Control::impedance&&cmd.control!=Control::absorbing)||
       !std::isfinite(cmd.value)||!std::isfinite(cmd.dValue)||
       !std::isfinite(cmd.impedance)||!std::isfinite(cmd.dImpedance)||
       !std::isfinite(offset)||cmd.impedance<0.||
       (cmd.control==Control::absorbing&&cmd.impedance!=0.)||
       (cmd.impedance==0.&&cmd.dImpedance!=0.))
        throw std::invalid_argument("invalid terminal command direction");
    // Z=0 admits a two-sided tangent only along the fixed-Z manifold.
}
inline double inverseInvariant(const port_tangent_detail::Law& law,double value){
    const auto m=law.material;
    if(m.kind==WallKind::vein)return vein::areaFromInvariant(value,m.a0,m.beta,m.rho);
    const double c0=law.speed(m.a0),c=c0+.25*value;
    if(!std::isfinite(c)||c<=0.)throw std::runtime_error("invalid arterial invariant");
    return m.a0*std::pow(c/c0,4.);
}
inline double referenceArea(const port_tangent_detail::Law& law,double p){
    const double a=law.inverse(p);
    if(!std::isfinite(a)||a<=0.||!port_tangent_detail::close(law.pressure(a),p,1e-8,1e-8))
        throw std::runtime_error("invalid absorbing reference");
    return a;
}
} // namespace terminal_port_detail

// Differentiate the converged local root, not its finite-tolerance iterations.
// An existing native sample can be reused only if its wall law, outgoing
// characteristic, terminal constraint and local characteristic slope agree.
inline PortDirection linearizeTerminalPortSample(End end,TerminalCommandDirection cmd,
    FaceDirection interior,FaceMaterial material,double wallOffset,const PortSample& sample){
    using namespace port_tangent_detail;
    terminal_port_detail::validate(end,cmd,interior,material,wallOffset);
    const Law law{material,wallOffset};
    const double s=axialSign(end),ai=interior.area,ui=s*interior.flow/ai,ci=law.speed(ai);
    requireSubcritical(ui,ci);
    const double a=sample.area,q=sample.outflow;
    if(!std::isfinite(a)||a<=0.||!std::isfinite(q))throw std::invalid_argument("invalid terminal sample");
    const double u=q/a,c=law.speed(a),p=law.pressure(a),i=law.invariant(a);
    requireSubcritical(u,c);
    const double w=ui+law.invariant(ai),dpda=material.rho*c*c/a;
    if(!std::isfinite(dpda)||dpda<=0.||
       !close(w,u+i,1e-12+1e-10*std::max(c,ci),1e-10)||
       !close(sample.waveSpeed,c,0.,1e-12)||
       !close(sample.pressure,p,1e-8,1e-12)||
       !close(sample.dPressureDOutflow,-dpda/(c-u),0.,1e-11))
        throw std::runtime_error("inconsistent terminal sample");
    const double dw=(s*interior.dFlow+(ci-ui)*interior.dArea)/ai;
    double da=0.,dq=0.;
    if(cmd.control==Control::impedance){
        const double z=cmd.impedance,zq=z*q;
        const double scale=std::max({std::abs(p),std::abs(cmd.value),std::abs(zq)});
        if(!std::isfinite(zq)||!std::isfinite(p-cmd.value-zq)||
           std::abs(p-cmd.value-zq)>2e-8+2e-13*scale)
            throw std::runtime_error("inconsistent impedance constraint");
        const double denom=dpda+z*(c-u);
        if(!std::isfinite(denom)||denom<=0.)throw std::runtime_error("invalid impedance derivative");
        da=(cmd.dValue+q*cmd.dImpedance+z*a*dw)/denom;
        dq=a*dw+(u-c)*da;
    }else{
        const double ar=terminal_port_detail::referenceArea(law,cmd.value);
        const double cr=law.speed(ar),ir=law.invariant(ar);
        if(!std::isfinite(cr)||cr<=0.||
           !close(u-i,-ir,1e-12+1e-10*std::max(c,cr),1e-10))
            throw std::runtime_error("inconsistent absorbing constraint");
        const double dir=cmd.dValue/(material.rho*cr);
        da=.5*(dw+dir)*a/c;
        dq=u*da+.5*a*(dw-dir);
    }
    const double dp=dpda*da;
    const spatial_detail::Jet area(a,da),axial(s*q,s*dq);
    const auto wall=spatial_detail::wall(area,material);
    const auto momentum=axial*axial/area+wall.phi;
    if(!std::isfinite(dw)||!std::isfinite(da)||!std::isfinite(dq)||!std::isfinite(dp)||
       !spatial_detail::finite(momentum)||!spatial_detail::finite(wall.speed))
        throw std::runtime_error("nonfinite terminal direction");
    return {sample,{a,s*q,da,s*dq},dp,dq,wall.speed.d,{s*q,momentum.v,s*dq,momentum.d,true}};
}

// Primal evaluation delegates to the unchanged native characteristic kernels.
inline PortDirection solveTerminalPortDirection(End end,TerminalCommandDirection cmd,
    FaceDirection interior,FaceMaterial material,double wallOffset){
    terminal_port_detail::validate(end,cmd,interior,material,wallOffset);
    const port_tangent_detail::Law law{material,wallOffset};
    port_tangent_detail::requireSubcritical(axialSign(end)*interior.flow/interior.area,law.speed(interior.area));
    const auto inv=[&](double a){return law.invariant(a);};
    const auto speed=[&](double a){return law.speed(a);};
    const auto pressure=[&](double a){return law.pressure(a);};
    const auto inverse=[&](double p){return law.inverse(p);};
    const auto inverseI=[&](double i){return terminal_port_detail::inverseInvariant(law,i);};
    const auto sample=cmd.control==Control::impedance?
        solveImpedancePort(end,cmd.value,cmd.impedance,interior.area,interior.flow,material.rho,inv,speed,pressure):
        solveAbsorbingPort(end,cmd.value,interior.area,interior.flow,material.rho,inv,speed,pressure,inverse,inverseI);
    return linearizeTerminalPortSample(end,cmd,interior,material,wallOffset,sample);
}
} // namespace eon::cardio1d
