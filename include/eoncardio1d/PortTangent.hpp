#pragma once
#include "Port.hpp"
#include "SpatialTangent.hpp"

namespace eon::cardio1d {
// Fixed-material, fixed-reference-pressure derivative of an elastic port.
// face and flux use signed AXIAL flow; sample and dOutflow use OUTWARD flow.
// No differentiation of the local Newton iterations or of a time advance.
struct PortDirection {
    PortSample sample;
    FaceDirection face;
    double dPressure,dOutflow,dWaveSpeed;
    FluxDirection flux;
};
namespace port_tangent_detail {
struct Law {
    FaceMaterial material;
    double referencePressure;
    double speed(double a) const {
        const auto m=material;
        return m.kind==WallKind::vein?vein::speed(a,m.a0,m.beta,m.rho):
            std::sqrt(m.beta*std::sqrt(a/m.a0)/2./m.rho);
    }
    double invariant(double a) const {
        const auto m=material;
        return m.kind==WallKind::vein?vein::invariant(a,m.a0,m.beta,m.rho):
            4.*(speed(a)-speed(m.a0));
    }
    double pressure(double a) const {
        const auto m=material;
        return referencePressure+(m.kind==WallKind::vein?vein::pressure(a,m.a0,m.beta):
            m.beta*(std::sqrt(a/m.a0)-1.));
    }
    double inverse(double p) const {
        const auto m=material;
        const double r=(p-referencePressure)/m.beta;
        if(m.kind==WallKind::vein)return m.a0*vein::ratioFromPressure(r);
        if(!(1.+r>0.))throw std::runtime_error("pressure outside arterial wall branch");
        return std::pow(1.+r,2)*m.a0;
    }
};
inline void validate(End end,Control control,double value,double direction,FaceDirection x,
                     FaceMaterial m,double referencePressure){
    spatial_detail::validate(x);spatial_detail::validate(m);
    if((end!=End::inlet&&end!=End::outlet)||
       (control!=Control::pressure&&control!=Control::outflow)||
       !std::isfinite(value)||!std::isfinite(direction)||!std::isfinite(referencePressure))
        throw std::invalid_argument("invalid or unsupported port direction input");
}
inline void requireSubcritical(double u,double c){
    if(!std::isfinite(u)||!std::isfinite(c)||c<=0.||!(c-std::abs(u)>1e-8*c))
        throw std::runtime_error("port tangent requires a margin from sonic states");
}
inline bool close(double a,double b,double atol,double rtol){
    return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=atol+rtol*std::max(std::abs(a),std::abs(b));
}
} // namespace port_tangent_detail

// Use a previously solved native port sample without another root solve.
// Check the wall law, command, outgoing characteristic and impedance
// before constructing its derivative. This is a local root derivative,
// not a derivative of finite-tolerance Newton stopping decisions.
inline PortDirection linearizePortSample(End end,Control control,double value,double dValue,
    FaceDirection interior,FaceMaterial material,double referencePressure,const PortSample& sample){
    using namespace port_tangent_detail;
    validate(end,control,value,dValue,interior,material,referencePressure);
    const Law law{material,referencePressure};
    const double s=axialSign(end),ai=interior.area,ui=s*interior.flow/ai,ci=law.speed(ai);
    requireSubcritical(ui,ci);
    const double a=sample.area,q=sample.outflow;
    if(!std::isfinite(a)||a<=0.||!std::isfinite(q))throw std::invalid_argument("invalid solved port state");
    const double c=law.speed(a),u=q/a,p=law.pressure(a);
    requireSubcritical(u,c);
    const double wi=ui+law.invariant(ai),w=u+law.invariant(a);
    const double z=-material.rho*c*c/(a*(c-u));
    const double wScale=std::max({c,ci,std::abs(w),std::abs(wi)});
    if(!std::isfinite(w)||!std::isfinite(wi)||std::abs(w-wi)>1e-12+1e-10*wScale||
       !close(sample.waveSpeed,c,0.,1e-12)||
       !close(sample.pressure,p,1e-8,1e-12)||!close(sample.dPressureDOutflow,z,0.,1e-11)||
       (control==Control::outflow?q!=value:!close(p,value,1e-8,1e-8)))
        throw std::runtime_error("inconsistent native port sample");
    const double dpda=material.rho*c*c/a;
    if(!std::isfinite(dpda)||dpda<=0.)throw std::runtime_error("invalid port wall derivative");
    // w = u_i + I(A_i), I'(A)=c/A, Q_out=A*(w-I(A)).
    const double dw=(s*interior.dFlow+(ci-ui)*interior.dArea)/ai;
    double da=0.,dq=0.,dp=0.;
    if(control==Control::pressure){
        dp=dValue;da=dp/dpda;dq=a*dw+(u-c)*da;
    }else{
        dq=dValue;da=(a*dw-dq)/(c-u);dp=dpda*da;
    }
    const spatial_detail::Jet area(a,da),axial(s*q,s*dq);
    const auto wall=spatial_detail::wall(area,material);
    const auto momentum=axial*axial/area+wall.phi;
    if(!std::isfinite(dw)||!std::isfinite(da)||!std::isfinite(dq)||!std::isfinite(dp)||
       !spatial_detail::finite(momentum)||!spatial_detail::finite(wall.speed))
        throw std::runtime_error("nonfinite port direction");
    return {sample,{a,s*q,da,s*dq},dp,dq,wall.speed.d,{s*q,momentum.v,s*dq,momentum.d,true}};
}

// Convenience path: reuse the production solvePort kernel for the primal.
inline PortDirection solvePortDirection(End end,Control control,double value,double dValue,
    FaceDirection interior,FaceMaterial material,double referencePressure){
    using namespace port_tangent_detail;
    validate(end,control,value,dValue,interior,material,referencePressure);
    const Law law{material,referencePressure};
    requireSubcritical(axialSign(end)*interior.flow/interior.area,law.speed(interior.area));
    const auto sample=solvePort(end,control,value,interior.area,interior.flow,material.rho,
        [&](double a){return law.invariant(a);},[&](double a){return law.speed(a);},
        [&](double a){return law.pressure(a);},[&](double p){return law.inverse(p);});
    return linearizePortSample(end,control,value,dValue,interior,material,referencePressure,sample);
}
} // namespace eon::cardio1d
