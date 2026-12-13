#pragma once
#include "ClosedLoop.hpp"
#include <eoncardio0d/cardio.hpp>
#include <exception>
#include <numeric>
#include <optional>
#include <set>
#include <type_traits>

namespace eon::cardio1d {
struct PressureBinding { std::size_t port; std::string node0d; };
struct PressureTrial {
    double startTime, endTime, volumeBefore, volumeAfter, inwardVolume, residual;
    Vector pressure, portInwardVolume;
    std::size_t substeps;
    Vector portInwardMoment, portInwardPressureWork;
};

// RK4 compatibility adapter: pressure nodes are external hydraulic ports,
// not physical storage. Every prescribed pressure must be bound exactly once.
// Integrate the upstream RK-stage weighted branch flows, never endpoint q.
class Cardio0DRK4Bridge {
    eon::cardio::Config cfg;
    std::vector<std::size_t> indices, ids;
    struct Leg { std::size_t branch; double sign; };
    std::vector<std::vector<Leg>> legs;
    eon::cardio::State accepted;
    std::optional<eon::cardio::State> pending;
    double clock=0, pendingTime=0, stepLimit;
    std::size_t substepLimit;
    static double volumeOf(const eon::cardio::State& y) {
        return 1e-6*std::accumulate(y.v.begin(),y.v.end(),0.0);
    }
public:
    Cardio0DRK4Bridge(eon::cardio::Config config,const std::vector<PortInfo>& ports,
        const std::vector<PressureBinding>& bindings,double maxStep,std::size_t maxSubsteps=10000)
        :cfg(std::move(config)),stepLimit(maxStep),substepLimit(maxSubsteps) {
        using eon::cardio::Activation;
        if(!cfg.rk4 || ports.empty() || ports.size()!=bindings.size() ||
           !std::isfinite(maxStep) || maxStep<=0 || !maxSubsteps)
            throw std::invalid_argument("RK4 bridge requires pressure ports and a positive step limit");
        std::set<std::size_t> used, usedPorts;
        for(const auto& p:ports) {
            if(!usedPorts.insert(p.node).second) throw std::invalid_argument("duplicate 1D port ID");
            const auto b=std::find_if(bindings.begin(),bindings.end(),[&](const auto& x){return x.port==p.node;});
            if(b==bindings.end()) throw std::invalid_argument("missing 0D pressure binding");
            const auto node=std::find_if(cfg.nodes.begin(),cfg.nodes.end(),[&](const auto& n){return n.name==b->node0d;});
            if(node==cfg.nodes.end() || node->activation!=Activation::pressure ||
               !used.insert(static_cast<std::size_t>(node-cfg.nodes.begin())).second)
                throw std::invalid_argument("binding must be a distinct 0D Pressure node");
            indices.push_back(static_cast<std::size_t>(node-cfg.nodes.begin())); ids.push_back(p.node);
            legs.emplace_back();
            for(std::size_t j=0;j<cfg.branches.size();++j) {
                if(cfg.branches[j].from==node->name) legs.back().push_back({j,1.});
                if(cfg.branches[j].to==node->name) legs.back().push_back({j,-1.});
            }
            if(legs.back().empty()) throw std::invalid_argument("disconnected pressure port");
        }
        for(std::size_t i=0;i<cfg.nodes.size();++i) {
            const auto& n=cfg.nodes[i];
            if(n.qsource!=0 || n.activation==Activation::junction ||
               (n.activation==Activation::pressure && !used.count(i)))
                throw std::invalid_argument("unbound pressure or external source in closed RK4 network");
        }
        accepted=eon::cardio::Network(cfg).initial();
    }
    double time() const noexcept {return clock;}
    double volume() const {return volumeOf(accepted);}
    const auto& state() const noexcept {return accepted;}
    const auto& ports() const noexcept {return ids;}
    Vector portPressures() const {
        Vector p; for(auto i:indices) p.push_back(pressureToSI(accepted.p.at(i))); return p;
    }
    bool hasTrial() const noexcept {return pending.has_value();}
    void rollback() noexcept {pending.reset();}
    void commit() {if(!pending) throw std::logic_error("no RK4 trial");commitPrepared();}
    void commitPrepared() noexcept {
        static_assert(std::is_nothrow_move_assignable_v<eon::cardio::State>);
        if(!pending) std::terminate();
        accepted=std::move(*pending);clock=pendingTime;pending.reset();
    }
    double maxStep() const noexcept {return stepLimit;}
    PressureTrial trialPressureWaveform(double dt,const PressureWaveform& waveform,std::size_t n) {
        rollback(); waveform.validate(indices.size());
        if(n<2||n>substepLimit)throw std::invalid_argument("invalid RK4 waveform substeps");
        return trialPressureImpl(dt,waveform.center,&waveform,n);
    }
    PressureTrial trialPressureWindow(double dt,const Vector& pressure) {
        return trialPressureImpl(dt,pressure,nullptr,0);
    }
private:
    PressureTrial trialPressureImpl(double dt,const Vector& pressure,const PressureWaveform* waveform,std::size_t requested) {
        rollback();finiteVector(pressure,indices.size());
        const double end=clock+dt;
        if(!std::isfinite(dt)||dt<=0||!std::isfinite(end)||end<=clock)
            throw std::invalid_argument("invalid RK4 trial window");
        auto config=cfg;
        for(std::size_t k=0;k<indices.size();++k) config.nodes[indices[k]].pext=pressureToMmHg(pressure[k]);
        const eon::cardio::Network network(config);
        auto y=accepted; double t=clock;
        PressureTrial result{clock,end,volume(),0.,0.,0.,pressure,Vector(ids.size(),0.),0};
        std::vector<long double> dv(ids.size(),0.), moment(ids.size(),0.), work(ids.size(),0.);
        result.portInwardMoment.resize(ids.size());result.portInwardPressureWork.resize(ids.size());
        // Divide the window into equal substeps instead of accumulating time
        // additions, which can leave a spurious roundoff-sized final step.
        const double count=waveform?static_cast<double>(requested):std::max(1.,std::ceil(std::nextafter(dt/stepLimit,0.)));
        if(!std::isfinite(count)||count>static_cast<double>(substepLimit))
            throw std::runtime_error("RK4 substep limit");
        const auto n=static_cast<std::size_t>(count);
        for(std::size_t j=0;j<n;++j) {
            const double next=(j+1==n)?end:clock+dt*(static_cast<double>(j+1)/count);
            const double h=next-t;
            const double timeRoundoff=4*std::numeric_limits<double>::epsilon()*std::max(std::abs(t),std::abs(next));
            if(!std::isfinite(h)||h<=0||h>stepLimit+timeRoundoff)
                throw std::runtime_error("RK4 substep violates time resolution or limit");
            double coordinate=0.;
            if(waveform) {
                coordinate=midpointCoordinate(j,n);
                for(std::size_t k=0;k<indices.size();++k)config.nodes[indices[k]].pext=pressureToMmHg(waveform->at(k,coordinate));
                y=eon::cardio::Network(config).step(next,h,y);
            } else y=network.step(next,h,y);
            if(y.qmean.size()!=cfg.branches.size()) throw std::logic_error("missing RK stage-mean flows");
            for(std::size_t k=0;k<ids.size();++k) {
                long double q=0;
                for(const auto& leg:legs[k]) q+=leg.sign*y.qmean.at(leg.branch);
                const long double transfer=static_cast<long double>(h)*1e-6L*q;
                dv[k]+=transfer;
                moment[k]+=coordinate*transfer;
                work[k]+=(waveform?waveform->at(k,coordinate):pressure[k])*transfer;
            }
            t=next;++result.substeps;
        }
        long double total=0;
        for(std::size_t k=0;k<ids.size();++k) {
            result.portInwardVolume[k]=static_cast<double>(dv[k]);total+=dv[k];
            result.portInwardMoment[k]=static_cast<double>(moment[k]);
            result.portInwardPressureWork[k]=static_cast<double>(work[k]);
        }
        finiteVector(result.portInwardMoment,ids.size());finiteVector(result.portInwardPressureWork,ids.size());
        finiteVector(result.portInwardVolume,ids.size());
        result.inwardVolume=static_cast<double>(total);result.volumeAfter=volumeOf(y);
        result.residual=result.volumeAfter-result.volumeBefore-result.inwardVolume;
        if(!std::isfinite(result.residual)) throw std::runtime_error("invalid RK4 volume balance");
        pending=std::move(y);pendingTime=end;return result;
    }
};

struct PressureCoupledStep {
    StepResult distributed;
    PressureTrial lumped;
    NewtonResult nonlinear; // x: common pressure in Pa, residual: scaled average-flow mismatch
    double totalResidual, pressureWorkResidual;
};

// Common piecewise-constant static pressure; each domain integrates its own
// actual flux. The residual is (V_1D,out - V_0D,in)/dt, not a difference
// between endpoint flows. RK4 is high order within 0D only; the macro coupling
// is piecewise constant and is not claimed to be fourth-order in time.
template<class Distributed,class Lumped>
PressureCoupledStep advancePressureClosedLoop(Distributed& one,Lumped& zero,double dt,
    const Vector& guess,const Vector& pressureScale,const Vector& flowScale,
    double cflFraction=0.8,double tolerance=1e-9,double volumeTolerance=1e-12) {
    static_assert(noexcept(one.commitPrepared()) && noexcept(zero.commitPrepared()) &&
                  noexcept(one.rollback()) && noexcept(zero.rollback()));
    one.rollback();zero.rollback();
    const double t=one.time(),end=t+dt;const auto m=one.ports().size();
    if(!std::isfinite(t)||t!=zero.time()||!std::isfinite(dt)||dt<=0||!std::isfinite(end)||end<=t||
       !m||m!=zero.ports().size()||guess.size()!=m||!std::isfinite(cflFraction)||cflFraction<=0||cflFraction>1||
       !std::isfinite(volumeTolerance)||volumeTolerance<=0)
        throw std::invalid_argument("incompatible pressure coupling controls");
    for(std::size_t k=0;k<m;++k) if(one.ports()[k].node!=zero.ports()[k])
        throw std::invalid_argument("pressure port order mismatch");
    try {
        StepResult a{};PressureTrial b{};
        auto residual=[&](const Vector& p) {
            std::vector<PortCommand> commands;commands.reserve(m);
            for(std::size_t k=0;k<m;++k) commands.push_back({one.ports()[k].node,Control::pressure,p[k]});
            a=one.trialWindow(dt,commands,cflFraction);b=zero.trialPressureWindow(dt,p);
            if(a.startTime!=t||a.endTime!=end||b.startTime!=t||b.endTime!=end||
               a.ports.size()!=m||b.pressure!=p||b.portInwardVolume.size()!=m)
                throw std::logic_error("invalid pressure trial exchange");
            Vector r(m);
            for(std::size_t k=0;k<m;++k) {
                if(a.ports[k].node!=one.ports()[k].node) throw std::logic_error("pressure trial port order");
                r[k]=(a.ports[k].outwardVolume-b.portInwardVolume[k])/dt;
            }
            return r;
        };
        auto n=interfaceNewton(guess,pressureScale,flowScale,residual,tolerance);
        auto r=residual(n.x);finiteVector(r,m);
        if(one.time()!=t||zero.time()!=t||one.volume()!=a.volumeBefore||zero.volume()!=b.volumeBefore||
           !one.hasTrial()||!zero.hasTrial()) throw std::logic_error("pressure trial mutated accepted state");
        auto balance=[&](long double v){if(!std::isfinite(v)||std::abs(v)>volumeTolerance)
            throw std::runtime_error("pressure coupling volume balance");};
        long double va=0,vb=0,work=0;
        for(std::size_t k=0;k<m;++k) {
            if(std::abs(r[k]/flowScale[k])>tolerance) throw std::runtime_error("replayed average flow residual");
            const auto& face=a.ports[k];const double p=n.x[k];
            const PortWindowExchange z{t,end,-b.portInwardVolume[k],p,-p*b.portInwardVolume[k]};
            const auto e=compareExchange(a.exchange(k),z);
            if(std::abs(e.pressure)>1e-6+1e-8*std::abs(p)) throw std::runtime_error("pressure port mismatch");
            balance(e.volume);
            const double expected=p*face.outwardVolume;
            if(!std::isfinite(expected)||std::abs(face.outwardPressureWork-expected)>1e-12+1e-8*std::abs(expected))
                throw std::runtime_error("pressure port work integration mismatch");
            va+=face.outwardVolume;vb+=b.portInwardVolume[k];work+=std::abs(e.pressureWork);
        }
        const long double aResidual=static_cast<long double>(a.volumeAfter)-a.volumeBefore+va;
        const long double bResidual=static_cast<long double>(b.volumeAfter)-b.volumeBefore-vb;
        const long double total=static_cast<long double>(a.volumeAfter)-a.volumeBefore+b.volumeAfter-b.volumeBefore;
        balance(aResidual);balance(bResidual);balance(total);
        // Independent audit of reported sums; do not allow errors to cancel.
        if(!std::isfinite(a.outwardVolume)||!std::isfinite(b.inwardVolume)||
           std::abs(va-a.outwardVolume)>1e-18L+1e-9L*std::abs(va)||
           std::abs(vb-b.inwardVolume)>1e-18L+1e-9L*std::abs(vb))
            throw std::runtime_error("pressure coupling aggregate exchange mismatch");
        balance(aResidual-a.volumeResidual);balance(bResidual-b.residual);
        if(!std::isfinite(static_cast<double>(work))) throw std::runtime_error("nonfinite pressure work mismatch");
        one.commitPrepared();zero.commitPrepared();
        return {std::move(a),std::move(b),std::move(n),static_cast<double>(total),static_cast<double>(work)};
    } catch(...) {one.rollback();zero.rollback();throw;}
}

template<class Distributed,class Lumped>
AdaptiveResult<PressureCoupledStep> advancePressureClosedLoopAdaptive(Distributed& one,Lumped& zero,double requested,
    const Vector& guess,const Vector& pressureScale,const Vector& flowScale,RetryPolicy policy={},
    double cflFraction=0.8,double tolerance=1e-9,double volumeTolerance=1e-12) {
    return retryStep(one.time(),requested,[&](double h){return advancePressureClosedLoop(one,zero,h,guess,
        pressureScale,flowScale,cflFraction,tolerance,volumeTolerance);},policy);
}
} // namespace eon::cardio1d
