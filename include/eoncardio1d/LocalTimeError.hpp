#pragma once
#include "CoupledNetwork.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eon::cardio1d {
// Read-only step-doubling diagnostic. Full and two-half paths are evaluated
// on separate committed clones, with identical held external commands.
// This estimates a difference, not a certified local truncation error.
// No state or load is published, and the caller chooses the next step.
struct LocalErrorControl {
    double relative=1e-3,areaAbsolute=1e-12,flowAbsolute=1e-10;
    double safety=.9,minFactor=.2,maxFactor=2.;
};
struct LocalErrorEstimate {double scaledDifference,suggestedDt; bool withinTolerance;};
inline LocalErrorEstimate estimateLocalError(const CoupledNetwork& initial,double dt,
        std::span<const PortCommand> commands,LocalErrorControl control={},
        double fraction=.5,std::size_t maxTicks=1024) {
    if(initial.hasTrial()||!initial.supportsLocalTime()||!std::isfinite(dt)||dt<=0||
       !std::isfinite(control.relative)||control.relative<=0||
       !std::isfinite(control.areaAbsolute)||control.areaAbsolute<=0||
       !std::isfinite(control.flowAbsolute)||control.flowAbsolute<=0||
       !std::isfinite(control.safety)||control.safety<=0||control.safety>1||
       !std::isfinite(control.minFactor)||control.minFactor<=0||control.minFactor>=1||
       !std::isfinite(control.maxFactor)||control.maxFactor<1)
        throw std::invalid_argument("invalid LTS error-estimation controls");
    const double t=initial.time(),mid=t+.5*dt,end=t+dt;
    if(!std::isfinite(end)||!(t<mid&&mid<end))
        throw std::invalid_argument("unrepresentable LTS step-doubling interval");
    auto full=initial.cloneCommitted(),fine=initial.cloneCommitted();
    full->trialLocalWindow(dt,commands,fraction,maxTicks);full->commit();
    fine->trialLocalWindow(mid-t,commands,fraction,maxTicks);fine->commit();
    fine->trialLocalWindow(end-fine->time(),commands,fraction,maxTicks);fine->commit();
    if(full->time()!=fine->time())throw std::runtime_error("LTS error comparison time mismatch");
    const auto a=full->committedFields(),b=fine->committedFields();
    if(a.size()!=b.size())throw std::logic_error("LTS error topology mismatch");
    double error=0.;
    auto compare=[&](const Vector& x,const Vector& y,double atol) {
        if(x.size()!=y.size()||x.empty())throw std::logic_error("LTS error field mismatch");
        for(std::size_t j=0;j<x.size();++j) {
            const double scale=atol+control.relative*std::max(std::abs(x[j]),std::abs(y[j]));
            const double e=std::abs(x[j]-y[j])/scale;
            if(!std::isfinite(scale)||!std::isfinite(e))throw std::runtime_error("nonfinite LTS error");
            error=std::max(error,e);
        }
    };
    for(std::size_t k=0;k<a.size();++k) {
        if(a[k].label!=b[k].label)throw std::logic_error("LTS error vessel mismatch");
        compare(a[k].area,b[k].area,control.areaAbsolute);
        compare(a[k].flow,b[k].flow,control.flowAbsolute);
    }
    // Heuristic for a first-order method with smooth local O(h^2) defect.
    const double factor=error==0?control.maxFactor:
        std::clamp(control.safety/std::sqrt(error),control.minFactor,control.maxFactor);
    const double suggestion=dt*factor;
    if(!std::isfinite(suggestion)||suggestion<=0)throw std::runtime_error("invalid suggested LTS step");
    return {error,suggestion,error<=1.};
}
} // namespace eon::cardio1d
