#pragma once
#include "Port.hpp"
#include <initializer_list>

namespace eon::cardio1d {
// Lumped signed loss between two subcritical elastic arterial faces. SI.
// linear: Pa s/m^3; quadratic: Pa s^2/m^6; inertial: Pa s^2/m^3.
struct StenosisLaw {
    double linear, quadratic, inertial;
    void validate() const {
        for(double k:{linear,quadratic,inertial})
            if(!std::isfinite(k)||k<0.)throw std::invalid_argument("invalid stenosis loss coefficient");
    }
};
struct StenosisSample {
    PortSample upstream,downstream;
    double flow, previousFlow, dt;
    double headDrop, resistiveDrop, inertialDrop, residual, residualDerivative;
    double dissipatedWork, storageChange, backwardEulerDefect; // J, over this step
};

// Independent of the legacy small-system Newton solve. Both callbacks resolve
// prescribed outward flow from an unchanged reconstructed interior state.
// They may be invoked many times. Publish only the final returned face states
// and update Qold only through the caller's accepted transaction.
// This is a local BE-inertia step, not a global tangent or higher-order law.
template<class Upstream,class Downstream>
StenosisSample solveStenosisCharacteristic(const StenosisLaw& law,double rho,
                                           double previousFlow,double dt,
                                           Upstream up,Downstream down) {
    law.validate();
    if(!std::isfinite(rho)||rho<=0.||!std::isfinite(previousFlow)||
       !std::isfinite(dt)||dt<=0.)throw std::invalid_argument("invalid stenosis density, history or timestep");
    const double inertia=law.inertial/dt;
    if(!std::isfinite(inertia))throw std::invalid_argument("overflowing stenosis inertial impedance");
    const auto evaluate=[&](double q) {
        if(!std::isfinite(q))throw std::runtime_error("nonfinite stenosis flow");
        const auto a=up(q),b=down(-q);
        const auto valid=[](const PortSample& f,double expected){
            return std::isfinite(f.area)&&f.area>0.&&std::isfinite(f.pressure)&&
                   std::isfinite(f.waveSpeed)&&f.waveSpeed>0.&&f.outflow==expected&&
                   std::abs(expected/f.area)<f.waveSpeed;
        };
        if(!valid(a,q)||!valid(b,-q))throw std::runtime_error("invalid or supercritical stenosis face");
        const double u=q/a.area,v=q/b.area,dq=q-previousFlow;
        const double drop=(a.pressure-b.pressure)+.5*rho*(u*u-v*v);
        const double resistive=law.linear*q+law.quadratic*q*std::abs(q);
        const double inertial=inertia*dq;
        const double r=drop-resistive-inertial;
        // On either outgoing characteristic dH/dQ_out=-rho*c/A.
        const double z=rho*(a.waveSpeed/a.area+b.waveSpeed/b.area)+
                       law.linear+2.*(law.quadratic*std::abs(q))+inertia;
        const double diss=(dt*q)*resistive;
        // BE work of the inertial term = change in stored inertial energy
        // plus a nonnegative numerical defect. Neither is viscous loss.
        const double storage=.5*law.inertial*dq*(q+previousFlow);
        const double defect=.5*law.inertial*dq*dq;
        for(double x:{drop,resistive,inertial,r,z,diss,storage,defect})
            if(!std::isfinite(x))throw std::runtime_error("nonfinite stenosis loss or tangent");
        if(z<=0.||diss<0.||defect<0.)throw std::runtime_error("invalid stenosis impedance or energy ledger");
        return StenosisSample{a,b,q,previousFlow,dt,drop,resistive,inertial,r,-z,diss,storage,defect};
    };
    const auto converged=[](const StenosisSample& s){
        const double scale=std::max({std::abs(s.headDrop),std::abs(s.resistiveDrop),std::abs(s.inertialDrop)});
        return std::abs(s.residual)<=1e-7+1e-10*scale;
    };
    auto current=evaluate(0.);
    // Prefer an admissible history guess if it reduces the initial residual.
    // An old flow need not be admissible at the current reconstructed faces.
    if(previousFlow!=0.) {
        try {
            const auto old=evaluate(previousFlow);
            if(std::abs(old.residual)<std::abs(current.residual))current=old;
        }catch(const std::runtime_error&){}
    }
    for(int k=0;k<80;++k){
        if(converged(current))return current;
        const double direction=-current.residual/current.residualDerivative;
        if(!std::isfinite(direction)||direction==0.)throw std::runtime_error("invalid stenosis Newton step");
        bool accepted=false;
        for(int ls=0;ls<48;++ls){
            const double q=current.flow+std::ldexp(direction,-ls);
            if(!std::isfinite(q)||q==current.flow)continue;
            try {
                const auto trial=evaluate(q);
                if(std::abs(trial.residual)<std::abs(current.residual)||converged(trial)){
                    current=trial;accepted=true;break;
                }
            }catch(const std::runtime_error&){} // inadmissible trial; backtrack
        }
        if(!accepted)throw std::runtime_error("no admissible stenosis root");
    }
    throw std::runtime_error("stenosis Newton iteration limit");
}
} // namespace eon::cardio1d
