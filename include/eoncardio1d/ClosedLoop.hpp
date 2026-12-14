#pragma once
#include "CoupledNetwork.hpp"
#include "AdaptiveStep.hpp"

namespace eon::cardio1d {
// Dimension-neutral hydraulic driver. Adapters supply trialWindow/trialStep,
// committed time/volume, port ordering, rollback and commitPrepared() noexcept.
// The caller must exclusively own both adapters until the transaction ends. No dependency on the concrete 0D solver or YAML parser.
struct LumpedTrial { Vector pressure; double volumeBefore, volumeAfter, inwardVolume, residual; };
struct CoupledStep { StepResult distributed; LumpedTrial lumped; NewtonResult nonlinear; double totalResidual; double pressureWorkResidual; };

// Explicit opt-in view for constant-flux, implicit BE/1D multirate coupling.
// It does not own the network; callers retain the usual exclusive ownership
// contract. No fallback, no commits in trialWindow and no change to the
// synchronous default. Frozen local predictors still limit temporal order.
class LocalTimeClosedLoopView {
    CoupledNetwork& network;
    std::size_t maxTicks;
public:
    explicit LocalTimeClosedLoopView(CoupledNetwork& n,std::size_t budget=1024)
        :network(n),maxTicks(budget) {
        if(!n.supportsLocalTime()||!budget||budget>1048576)
            throw std::invalid_argument("unsupported LTS closed-loop configuration");
    }
    const auto& ports() const noexcept {return network.ports();}
    double time() const noexcept {return network.time();}
    double volume() const noexcept {return network.volume();}
    bool hasTrial() const noexcept {return network.hasTrial();}
    void rollback() noexcept {network.rollback();}
    void commitPrepared() noexcept {network.commitPrepared();}
    StepResult trialWindow(double dt,std::span<const PortCommand> commands,double fraction) {
        return network.trialLocalWindow(dt,commands,fraction,maxTicks).step;
    }
};

// Constant flux per macrostep; exact equal-and-opposite transferred volume.
// BE end pressure is matched to average 1D flux-face pressure (first-order
// coupled time accuracy only). No commit occurs on a failed iteration/check.
template<class Distributed,class Lumped>
inline CoupledStep advanceClosedLoop(Distributed& one,Lumped& zero,double dt,
                                     const Vector& guess,const Vector& flowScale,
                                     const Vector& pressureScale,double cflFraction=0.8,
                                     double pressureTolerance=1e-8,double volumeTolerance=1e-10) {
    static_assert(noexcept(one.commitPrepared()) && noexcept(zero.commitPrepared()),
                  "both prepared commits must be non-throwing");
    static_assert(noexcept(one.rollback()) && noexcept(zero.rollback()),
                  "both rollbacks must be non-throwing");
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
        finiteVector(r,n.x.size());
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
        // Port transfers are not merely global mass diagnostics: every constant
        // commanded flux must be integrated correctly, even when the two ports
        // cancel. Use a separate tight, scale-aware exchange tolerance.
        const auto closeExchange=[](long double a,long double b,long double scale,long double floor) {
            return std::isfinite(a) && std::isfinite(b) && std::isfinite(scale) &&
                std::abs(a-b)<=floor+1e-9L*scale;
        };
        long double workResidual=0, sumPortVolume=0, sumExpectedVolume=0, volumeScale=0;
        for(std::size_t k=0;k<r.size();++k) {
            const PortWindowExchange lumped{a.startTime,a.endTime,-dt*n.x[k],b.pressure[k],-dt*n.x[k]*b.pressure[k]};
            const auto balance=compareExchange(a.exchange(k),lumped);
            const auto& p=a.ports[k];
            const long double v=static_cast<long double>(dt)*n.x[k];
            const long double vScale=std::max(std::abs(v),std::abs(static_cast<long double>(p.outwardVolume)));
            if(!closeExchange(p.outwardVolume,v,vScale,1e-18L) ||
               std::abs(balance.volume)>volumeTolerance)
                throw std::runtime_error("individual port volume exchange mismatch");
            const long double expectedWork=static_cast<long double>(p.meanPressure)*p.outwardVolume;
            const long double wScale=std::max(std::abs(expectedWork),std::abs(static_cast<long double>(p.outwardPressureWork)));
            // q is constant on this window, so integral(p*q dt)=mean(p)*integral(q dt).
            if(!closeExchange(p.outwardPressureWork,expectedWork,wScale,1e-12L) ||
               !std::isfinite(balance.pressureWork))
                throw std::runtime_error("individual port static pressure work mismatch");
            sumPortVolume+=p.outwardVolume; sumExpectedVolume+=v; volumeScale+=vScale;
            workResidual+=std::abs(balance.pressureWork);
        }
        if(!closeExchange(a.outwardVolume,sumPortVolume,volumeScale,1e-18L) ||
           !closeExchange(b.inwardVolume,sumExpectedVolume,volumeScale,1e-18L) ||
           !std::isfinite(static_cast<double>(workResidual)))
            throw std::runtime_error("aggregate port exchange mismatch");
        // No throwing operation between the two prepared commits.
        one.commitPrepared(); zero.commitPrepared();
        return {std::move(a),std::move(b),std::move(n),total,static_cast<double>(workResidual)};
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
