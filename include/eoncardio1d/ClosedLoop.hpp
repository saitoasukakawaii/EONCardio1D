#pragma once
#include "CoupledNetwork.hpp"
#include "AdaptiveStep.hpp"

namespace eon::cardio1d {
// Dimension-neutral hydraulic driver. Adapters supply trialWindow/trialStep,
// committed time/volume, port ordering, rollback and a non-failing prepared
// commit. No dependency on the concrete 0D solver or YAML parser.
struct LumpedTrial { Vector pressure; double volumeBefore, volumeAfter, inwardVolume, residual; };
struct CoupledStep { StepResult distributed; LumpedTrial lumped; NewtonResult nonlinear; double totalResidual; double pressureWorkResidual; };

// Constant flux per macrostep; exact equal-and-opposite transferred volume.
// BE end pressure is matched to average 1D flux-face pressure (first-order
// coupled time accuracy only). No commit occurs on a failed iteration/check.
template<class Distributed,class Lumped>
inline CoupledStep advanceClosedLoop(Distributed& one,Lumped& zero,double dt,
                                     const Vector& guess,const Vector& flowScale,
                                     const Vector& pressureScale,double cflFraction=0.8,
                                     double pressureTolerance=1e-8,double volumeTolerance=1e-10) {
    one.rollback(); zero.rollback();
    const double t=one.time(), end=t+dt;
    if(!std::isfinite(t) || t!=zero.time() || !std::isfinite(dt) || dt<=0 ||
       !std::isfinite(end) || end<=t || one.ports().empty() ||
       one.ports().size()!=zero.ports().size() || guess.size()!=one.ports().size() ||
       !std::isfinite(cflFraction) || cflFraction<=0 || cflFraction>1 ||
       !std::isfinite(volumeTolerance) || volumeTolerance<=0)
        throw std::invalid_argument("incompatible coupling state or tolerance");
    for(std::size_t k=0;k<one.ports().size();++k)
        if(one.ports()[k].node!=zero.ports()[k]) throw std::invalid_argument("port order mismatch");
    try {
        StepResult a{}; LumpedTrial b{};
        auto residual=[&](const Vector& q) {
            std::vector<PortCommand> c;
            for(std::size_t k=0;k<q.size();++k) c.push_back({one.ports().at(k).node,Control::outflow,q[k]});
            a=one.trialWindow(dt,c,cflFraction); b=zero.trialStep(dt,q);
            if(a.startTime!=t || a.endTime!=end || a.ports.size()!=q.size() || b.pressure.size()!=q.size())
                throw std::logic_error("incompatible trial exchange record");
            Vector r(q.size());
            for(std::size_t k=0;k<q.size();++k) {
                if(a.ports[k].node!=one.ports()[k].node)
                    throw std::logic_error("trial port order mismatch");
                r[k]=a.ports[k].meanPressure-b.pressure[k];
            }
            return r;
        };
        auto n=interfaceNewton(guess,flowScale,pressureScale,residual,pressureTolerance);
        const auto r=residual(n.x); // re-evaluate exact accepted candidate
        for(std::size_t k=0;k<r.size();++k)
            if(std::abs(r[k]/pressureScale[k])>pressureTolerance)
                throw std::runtime_error("replayed interface pressure residual");
        const double total=(a.volumeAfter-a.volumeBefore)+(b.volumeAfter-b.volumeBefore);
        const double oneResidual=a.volumeAfter-a.volumeBefore+a.outwardVolume;
        const double zeroResidual=b.volumeAfter-b.volumeBefore-b.inwardVolume;
        // Recompute conservation from raw endpoint volumes instead of trusting
        // adapter diagnostics. Both subdomains must remain at their old time.
        if(one.time()!=t || zero.time()!=t || one.volume()!=a.volumeBefore || zero.volume()!=b.volumeBefore)
            throw std::logic_error("trial mutated committed time or volume");
        if(!std::isfinite(total) || !std::isfinite(oneResidual) || !std::isfinite(zeroResidual) ||
           std::abs(oneResidual)>volumeTolerance || std::abs(zeroResidual)>volumeTolerance ||
           !std::isfinite(a.volumeResidual) || !std::isfinite(b.residual) ||
           std::abs(a.volumeResidual-oneResidual)>volumeTolerance ||
           std::abs(b.residual-zeroResidual)>volumeTolerance ||
           std::abs(a.outwardVolume-b.inwardVolume)>volumeTolerance ||
           std::abs(total)>volumeTolerance || !one.hasTrial() || !zero.hasTrial())
            throw std::runtime_error("coupled volume balance failed");
        double workResidual=0;
        for(std::size_t k=0;k<r.size();++k) {
            const PortWindowExchange lumped{a.startTime,a.endTime,-dt*n.x[k],b.pressure[k],-dt*n.x[k]*b.pressure[k]};
            const auto balance=compareExchange(a.exchange(k),lumped);
            if(std::abs(balance.volume)>volumeTolerance || !std::isfinite(balance.pressureWork))
                throw std::runtime_error("individual port exchange mismatch");
            workResidual+=std::abs(balance.pressureWork);
        }
        // Contract: after successful hasTrial() checks both commits are
        // non-failing state moves in a single-threaded caller.
        one.commit(); zero.commit();
        return {std::move(a),std::move(b),std::move(n),total,workResidual};
    } catch (...) {one.rollback(); zero.rollback(); throw;}
}
// Retry an entire rejected window, not a partial 1D substep. The caller
// advances its outer schedule by acceptedDt, not the originally requested dt.
template<class Distributed,class Lumped>
inline AdaptiveResult<CoupledStep> advanceClosedLoopAdaptive(
    Distributed& one,Lumped& zero,double requested,
    const Vector& guess,const Vector& flowScale,const Vector& pressureScale,
    RetryPolicy policy={},double cflFraction=0.8,
    double pressureTolerance=1e-8,double volumeTolerance=1e-10) {
    return retryStep(one.time(),requested,[&](double h) {
        return advanceClosedLoop(one,zero,h,guess,flowScale,pressureScale,
                                 cflFraction,pressureTolerance,volumeTolerance);
    },policy);
}
} // namespace eon::cardio1d
