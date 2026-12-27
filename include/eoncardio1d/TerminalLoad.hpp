#pragma once
#include <cmath>
#include <initializer_list>
#include <stdexcept>

namespace eon::cardio1d {
// R/RCR peripheral load in SI. Positive flow leaves the vessel and enters
// the load. pc is absolute gauge pressure at the compliance node. A held
// inflow over a step has an exact solution; use its mean pressure, not the
// endpoint, to match the finite-volume boundary quadrature.
struct TerminalLoad {
    double rp, rd, compliance, reservoir;
    void validate() const {
        if(!std::isfinite(rp)||rp<0||!std::isfinite(rd)||rd<=0||
           !std::isfinite(compliance)||compliance<0||!std::isfinite(reservoir)||
           (compliance==0 && rp!=0)) throw std::invalid_argument("invalid R/RCR load");
    }
};
struct Outlet {TerminalLoad law;double pc, q=0;};
struct LoadTrial {
    double pressure, nextPc, distalVolume, storageChange, dPressureDFlow;
};
inline LoadTrial trialLoad(const TerminalLoad& load,double pc,double q,double dt) {
    load.validate();
    if(!std::isfinite(pc)||!std::isfinite(q)||!std::isfinite(dt)||dt<=0)
        throw std::invalid_argument("invalid terminal trial");
    if(load.compliance==0) {
        const double p=load.reservoir+load.rd*q, volume=q*dt;
        if(!std::isfinite(p)||!std::isfinite(volume))throw std::runtime_error("resistor overflow");
        return {p,load.reservoir,volume,0.,load.rd};
    }
    const double x=dt/(load.rd*load.compliance);
    if(!std::isfinite(x)||x<=0)throw std::runtime_error("invalid terminal relaxation time");
    const double oneMinusExp=-std::expm1(-x);
    // 1 - (1-exp(-x))/x, cancellation-safe at small dt/tau.
    const double g=x<1e-3?x*(.5+x*(-1./6.+x*(1./24.+x*(-1./120.+x/720.)))):
        1.-oneMinusExp/x;
    // Keep both weights. For stiff loads 1-g can round to zero. Work
    // about the reservoir so the distal volume survives even when the
    // mean pressure increment is below one ulp of the pressure offset.
    const double lag=oneMinusExp/x;
    const double offset=pc-load.reservoir;
    const double delta=load.rd*q-offset;
    const double next=x<.5 ? pc+oneMinusExp*delta :
        (load.reservoir+load.rd*q)-std::exp(-x)*delta;
    const double intercept=g<.5 ? pc-g*offset : load.reservoir+lag*offset;
    const double impedance=load.rp+load.rd*g;
    const LoadTrial result{intercept+impedance*q,next,dt*(lag*(offset/load.rd)+g*q),
        load.compliance*oneMinusExp*delta,impedance};
    for(double v:{result.pressure,result.nextPc,result.distalVolume,result.storageChange,result.dPressureDFlow})
        if(!std::isfinite(v))throw std::runtime_error("nonfinite terminal response");
    return result;
}
} // namespace eon::cardio1d
