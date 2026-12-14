#pragma once
#include "CoupledNetwork.hpp"
#include "AdaptiveStep.hpp"
#include "LoadedNetwork.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eon::cardio1d {
// The scaled full-versus-two-half defect is a numerical indicator, not a
// certified truncation error. External commands/inlet are held on the window.
struct LocalErrorControl {
    double relative=1e-3,areaAbsolute=1e-12,flowAbsolute=1e-10;
    double safety=.9,minFactor=.2,maxFactor=2.;
    double pressureAbsolute=1.; // Pa, used for R/RCR capacitor states
};
struct LocalErrorEstimate {double scaledDifference,suggestedDt; bool withinTolerance;};
struct LocalControlledStep {LocalStepResult accepted; LocalErrorEstimate estimate;};

namespace local_error_detail {
inline void validate(const CoupledNetwork& n,double dt,const LocalErrorControl& c) {
    if(n.hasTrial()||!n.supportsLocalTime()||!std::isfinite(dt)||dt<=0||
       !std::isfinite(c.relative)||c.relative<=0||
       !std::isfinite(c.areaAbsolute)||c.areaAbsolute<=0||
       !std::isfinite(c.flowAbsolute)||c.flowAbsolute<=0||
       !std::isfinite(c.pressureAbsolute)||c.pressureAbsolute<=0||
       !std::isfinite(c.safety)||c.safety<=0||c.safety>1||
       !std::isfinite(c.minFactor)||c.minFactor<=0||c.minFactor>=1||
       !std::isfinite(c.maxFactor)||c.maxFactor<1)
        throw std::invalid_argument("invalid LTS error-estimation controls");
}
struct Interval {double first,end;};
inline Interval split(double t,double dt) {
    const double mid=t+.5*dt,end=t+dt;
    if(!std::isfinite(end)||!(t<mid&&mid<end))
        throw std::runtime_error("unrepresentable LTS step-doubling interval");
    return {mid-t,end};
}
inline double scaled(double x,double y,double atol,double rtol) {
    const double scale=atol+rtol*std::max(std::abs(x),std::abs(y));
    const double e=std::abs(x-y)/scale;
    if(!std::isfinite(scale)||scale<=0||!std::isfinite(e))
        throw std::runtime_error("nonfinite LTS error");
    return e;
}
inline double fields(const std::vector<VesselSnapshot>& a,
                     const std::vector<VesselSnapshot>& b,const LocalErrorControl& c) {
    if(a.empty()||a.size()!=b.size())throw std::logic_error("LTS error topology mismatch");
    double error=0.;
    auto compare=[&](const Vector& x,const Vector& y,double atol) {
        if(x.size()!=y.size()||x.empty())throw std::logic_error("LTS error field mismatch");
        for(std::size_t j=0;j<x.size();++j)
            error=std::max(error,scaled(x[j],y[j],atol,c.relative));
    };
    for(std::size_t k=0;k<a.size();++k) {
        if(a[k].label!=b[k].label||a[k].positionM!=b[k].positionM)
            throw std::logic_error("LTS error vessel mismatch");
        compare(a[k].area,b[k].area,c.areaAbsolute);
        compare(a[k].flow,b[k].flow,c.flowAbsolute);
    }
    return error;
}
inline double exchanges(const StepResult& a,const StepResult& b,const StepResult& d,
                        const LocalErrorControl& c) {
    if(a.startTime!=b.startTime||b.endTime!=d.startTime||a.endTime!=d.endTime||
       a.ports.size()!=b.ports.size()||a.ports.size()!=d.ports.size())
        throw std::logic_error("LTS error exchange interval mismatch");
    double error=0.;
    const double atol=c.flowAbsolute*(a.endTime-a.startTime);
    for(std::size_t k=0;k<a.ports.size();++k) {
        if(a.ports[k].node!=b.ports[k].node||a.ports[k].node!=d.ports[k].node)
            throw std::logic_error("LTS error port order mismatch");
        error=std::max(error,scaled(a.ports[k].outwardVolume,
            b.ports[k].outwardVolume+d.ports[k].outwardVolume,atol,c.relative));
    }
    return error;
}
inline LocalErrorEstimate suggest(double error,double dt,const LocalErrorControl& c) {
    // Smooth first-order method heuristic, not an order assertion.
    const double factor=error==0?c.maxFactor:
        std::clamp(c.safety/std::sqrt(error),c.minFactor,c.maxFactor);
    const double next=dt*factor;
    if(!std::isfinite(error)||error<0||!std::isfinite(next)||next<=0)
        throw std::runtime_error("invalid suggested LTS step");
    return {error,next,error<=1.};
}
} // namespace local_error_detail

// Read-only legacy diagnostic (cell A/Q only). Never publishes a state.
inline LocalErrorEstimate estimateLocalError(const CoupledNetwork& initial,double dt,
        std::span<const PortCommand> commands,LocalErrorControl control={},
        double fraction=.5,std::size_t maxTicks=1024) {
    using namespace local_error_detail;
    validate(initial,dt,control);
    const auto interval=split(initial.time(),dt);
    auto full=initial.cloneCommitted(),fine=initial.cloneCommitted();
    full->trialLocalWindow(dt,commands,fraction,maxTicks);full->commit();
    fine->trialLocalWindow(interval.first,commands,fraction,maxTicks);fine->commit();
    fine->trialLocalWindow(interval.end-fine->time(),commands,fraction,maxTicks);fine->commit();
    if(full->time()!=fine->time())throw std::runtime_error("LTS error comparison time mismatch");
    return suggest(fields(full->committedFields(),fine->committedFields(),control),dt,control);
}

// Error-controlled actual step. Compare a full pending trial to a private
// two-half reference; publish that exact full trial only when the defect is
// within tolerance. No replay and no change to the accepted state on reject.
// The next suggested dt is advisory; retryStep reduces rejected attempts.
inline AdaptiveResult<LocalControlledStep> advanceLocalErrorControlled(
        CoupledNetwork& net,double requested,std::span<const PortCommand> commands,
        LocalErrorControl control={},RetryPolicy retry={},double fraction=.5,
        std::size_t maxTicks=1024) {
    using namespace local_error_detail;
    validate(net,requested,control);
    return retryStep(net.time(),requested,[&](double h) {
        const auto interval=split(net.time(),h);
        auto fine=net.cloneCommitted();
        auto b=fine->trialLocalWindow(interval.first,commands,fraction,maxTicks);fine->commit();
        auto d=fine->trialLocalWindow(interval.end-fine->time(),commands,fraction,maxTicks);fine->commit();
        try {
            auto a=net.trialLocalWindow(h,commands,fraction,maxTicks);
            double error=fields(net.trialFields(),fine->committedFields(),control);
            error=std::max(error,exchanges(a.step,b.step,d.step,control));
            const auto estimate=suggest(error,h,control);
            if(!estimate.withinTolerance)throw std::runtime_error("LTS error tolerance exceeded");
            net.commitPrepared();
            return LocalControlledStep{std::move(a),estimate};
        }catch(...){net.rollback();throw;}
    },retry);
}

// R/RCR extension: compare the capacitor endpoint, last outlet flow and
// integrated distal transfers as well as 1D fields and each interface volume.
// Publish all scalar load states with the accepted 1D full trial. No generic
// coupled 0D state or variable-inlet waveform error claim is made.
inline AdaptiveResult<LocalControlledStep> advanceLoadedLocalErrorControlled(
        CoupledNetwork& net,std::vector<Outlet>& loads,double requested,double input,
        LocalErrorControl control={},RetryPolicy retry={},double fraction=.5,
        std::size_t maxTicks=1024) {
    using namespace local_error_detail;
    static_assert(std::is_nothrow_copy_assignable_v<Outlet>);
    validate(net,requested,control);
    return retryStep(net.time(),requested,[&](double h) {
        const auto interval=split(net.time(),h);
        auto fine=net.cloneCommitted();
        auto fineLoads=loads;
        auto b=advanceLoadedNetworkLocal(*fine,fineLoads,interval.first,input,fraction,maxTicks);
        auto d=advanceLoadedNetworkLocal(*fine,fineLoads,interval.end-fine->time(),input,fraction,maxTicks);
        try {
            auto a=net.trialLocalLoadedWindow(h,input,loads,fraction,maxTicks);
            if(a.loads.size()!=loads.size()||b.loads.size()!=loads.size()||
               d.loads.size()!=loads.size())throw std::logic_error("LTS error load order mismatch");
            double error=fields(net.trialFields(),fine->committedFields(),control);
            error=std::max(error,exchanges(a.step,b.step,d.step,control));
            const double volumeAtol=control.flowAbsolute*(a.step.endTime-a.step.startTime);
            for(std::size_t k=0;k<loads.size();++k) {
                const auto& x=a.loads[k];
                error=std::max(error,scaled(x.final.pc,fineLoads[k].pc,
                                           control.pressureAbsolute,control.relative));
                error=std::max(error,scaled(x.final.q,fineLoads[k].q,
                                           control.flowAbsolute,control.relative));
                error=std::max(error,scaled(x.distalVolume,
                    b.loads[k].distalVolume+d.loads[k].distalVolume,volumeAtol,control.relative));
            }
            const auto estimate=suggest(error,h,control);
            if(!estimate.withinTolerance)throw std::runtime_error("loaded LTS error tolerance exceeded");
            net.commitPrepared();
            for(std::size_t k=0;k<loads.size();++k)loads[k]=a.loads[k].final;
            return LocalControlledStep{std::move(a),estimate};
        }catch(...){net.rollback();throw;}
    },retry);
}
} // namespace eon::cardio1d
