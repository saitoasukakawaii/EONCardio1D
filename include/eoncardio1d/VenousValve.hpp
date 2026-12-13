#pragma once
#include "Port.hpp"
#include <utility>

namespace eon::cardio1d {
// Massless one-way valve. Pressures are total hydraulic pressures in Pa,
// Q is positive along the configured parent -> daughter direction.
// Open: H_up-H_down = crackingPressure + resistance*Q.
// Closed: Q=0, H_up-H_down <= crackingPressure. No regurgitation or leaflet DOF.
struct ValveLaw {
    double resistance;       // Pa s / m^3
    double crackingPressure; // Pa
    void validate() const {
        if(!std::isfinite(resistance)||resistance<0||!std::isfinite(crackingPressure)||crackingPressure<0)
            throw std::invalid_argument("invalid venous valve coefficients");
    }
};
struct ValveSample {
    PortSample upstream, downstream;
    double flow=0, headDrop=0, lossPower=0; // m^3/s, Pa, W
    bool open=false;
};
// The callbacks resolve the outgoing characteristic at Q and -Q respectively.
// Each evaluation must use the SAME reconstructed interior state. The caller
// publishes the final returned face states (not the last attempted stencil).
template<class Upstream,class Downstream>
ValveSample solveVenousValve(const ValveLaw& law,double rho,Upstream up,Downstream down) {
    law.validate();
    if(!std::isfinite(rho)||rho<=0)throw std::invalid_argument("invalid valve density");
    auto eval=[&](double q) {
        auto a=up(q),b=down(-q);
        auto valid=[](const PortSample& s,double qExpected){
            return std::isfinite(s.area)&&s.area>0&&std::isfinite(s.pressure)&&
                std::isfinite(s.waveSpeed)&&s.waveSpeed>0&&s.outflow==qExpected&&
                std::abs(s.outflow/s.area)<s.waveSpeed;
        };
        if(!valid(a,q)||!valid(b,-q))throw std::runtime_error("incompatible valve face");
        const double du=q/a.area,dv=q/b.area;
        const double drop=a.pressure-b.pressure+0.5*rho*(du*du-dv*dv);
        const double loss=q*drop;
        if(!std::isfinite(drop)||!std::isfinite(loss))throw std::runtime_error("nonfinite valve response");
        return ValveSample{a,b,q,drop,loss,q>0};
    };
    auto current=eval(0.);
    if(current.headDrop<=law.crackingPressure)return current;
    auto residual=[&](const ValveSample& s){return s.headDrop-law.crackingPressure-law.resistance*s.flow;};
    // Along a subcritical outgoing characteristic dH/dQ_out=-rho*c/A.
    // This is strictly negative even on a collapsed venous wall-law branch.
    const double tol=1e-9+1e-10*std::max(std::abs(current.headDrop),law.crackingPressure);
    for(int k=0;k<80;++k) {
        const double r=residual(current);
        if(current.open&&std::abs(r)<=tol) {
            if(current.lossPower<0)throw std::runtime_error("negative valve dissipation");
            return current;
        }
        const double z=rho*(current.upstream.waveSpeed/current.upstream.area+
                            current.downstream.waveSpeed/current.downstream.area)+law.resistance;
        if(!std::isfinite(z)||z<=0)throw std::runtime_error("invalid valve tangent");
        bool accepted=false;
        for(int ls=0;ls<36;++ls) {
            const double candidate=current.flow+std::ldexp(r/z,-ls);
            if(!std::isfinite(candidate)||candidate<=0||candidate==current.flow)continue;
            try {
                auto trial=eval(candidate);
                if(std::abs(residual(trial))<std::abs(r)) {current=trial;accepted=true;break;}
            } catch(const std::runtime_error&) { /* backtrack on inadmissible face */ }
        }
        if(!accepted)throw std::runtime_error("no admissible venous valve root");
    }
    throw std::runtime_error("venous valve iteration limit");
}
} // namespace eon::cardio1d
