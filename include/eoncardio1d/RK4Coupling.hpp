#pragma once
#include "ClosedLoop.hpp"
#include "TimeGrid.hpp"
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
        const auto n=waveform?requested:windowSubsteps(clock,end,stepLimit,substepLimit);
        for(std::size_t j=0;j<n;++j) {
            const double next=windowEndpoint(clock,dt,j+1,n);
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

enum class PressureMethod { newton, broyden };

// Use one history per coupled simulation. Only the scaled matrix survives
// between accepted windows. Invalidate it after reconfiguring a model.
struct PressureInterface {
    PressureMethod method=PressureMethod::newton;
    InterfaceSolveStats stats{}; // successful attempt, includes final replay
    Matrix matrix;
    std::vector<std::size_t> ports;
    Vector pressureScale, flowScale;
    double endTime=0., dt=0., cflFraction=0.;

    void reset() noexcept {matrix.clear();}
    bool compatible(const PressureInterface& next,double time) const {
        return method==PressureMethod::broyden && !matrix.empty() && endTime==time &&
            ports==next.ports && pressureScale==next.pressureScale && flowScale==next.flowScale &&
            cflFraction==next.cflFraction &&
            std::abs(next.dt-dt)<=std::min(.25*dt,clock_detail::resolution(time,next.endTime));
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
    double cflFraction=0.8,double tolerance=1e-9,double volumeTolerance=1e-12,
    PressureInterface* solver=nullptr) {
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
               a.ports.size()!=m||b.pressure!=p||b.portInwardVolume.size()!=m||b.portInwardPressureWork.size()!=m)
                throw std::logic_error("invalid pressure trial exchange");
            Vector r(m);
            for(std::size_t k=0;k<m;++k) {
                if(a.ports[k].node!=one.ports()[k].node) throw std::logic_error("pressure trial port order");
                r[k]=(a.ports[k].outwardVolume-b.portInwardVolume[k])/dt;
            }
            return r;
        };
        PressureInterface next;
        if(solver) next.method=solver->method;
        NewtonResult n;
        if(next.method==PressureMethod::broyden) {
            next.pressureScale=pressureScale;next.flowScale=flowScale;
            next.endTime=end;next.dt=dt;next.cflFraction=cflFraction;
            for(const auto& port:one.ports()) next.ports.push_back(port.node);
            if(solver->compatible(next,t)) next.matrix=solver->matrix;
            try {
                n=interface_detail::solve(guess,pressureScale,flowScale,residual,tolerance,20,&next.matrix,next.stats);
            } catch(const std::runtime_error&) {
                // Last safeguard before adaptive subdivision. Restart the same
                // window from its original guess with ordinary damped Newton.
                next.reset();next.stats.fallbackNewton=true;
                n=interface_detail::solve(guess,pressureScale,flowScale,residual,tolerance,20,nullptr,next.stats);
            }
        } else if(next.method==PressureMethod::newton) {
            n=interfaceNewton(guess,pressureScale,flowScale,residual,tolerance,20,&next.stats);
        } else throw std::invalid_argument("unknown pressure interface method");
        ++next.stats.evaluations;
        auto r=residual(n.x);finiteVector(r,m);
        if(one.time()!=t||zero.time()!=t||one.volume()!=a.volumeBefore||zero.volume()!=b.volumeBefore||
           !one.hasTrial()||!zero.hasTrial()) throw std::logic_error("pressure trial mutated accepted state");
        auto balance=[&](long double v){if(!std::isfinite(v)||std::abs(v)>volumeTolerance)
            throw std::runtime_error("pressure coupling volume balance");};
        long double va=0,vb=0,work=0;
        for(std::size_t k=0;k<m;++k) {
            if(std::abs(r[k]/flowScale[k])>tolerance) throw std::runtime_error("replayed average flow residual");
            const auto& face=a.ports[k];const double p=n.x[k];
            const double expected0=p*b.portInwardVolume[k];
            if(!std::isfinite(expected0)||!std::isfinite(b.portInwardPressureWork[k])||
               std::abs(b.portInwardPressureWork[k]-expected0)>1e-12+1e-8*std::abs(expected0))
                throw std::runtime_error("0D pressure work integration mismatch");
            const PortWindowExchange z{t,end,-b.portInwardVolume[k],p,-b.portInwardPressureWork[k]};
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
        static_assert(std::is_nothrow_move_assignable_v<PressureInterface>);
        one.commitPrepared();zero.commitPrepared();
        if(solver) *solver=std::move(next);
        return {std::move(a),std::move(b),std::move(n),static_cast<double>(total),static_cast<double>(work)};
    } catch(...) {one.rollback();zero.rollback();throw;}
}

template<class Distributed,class Lumped>
AdaptiveResult<PressureCoupledStep> advancePressureClosedLoopAdaptive(Distributed& one,Lumped& zero,double requested,
    const Vector& guess,const Vector& pressureScale,const Vector& flowScale,RetryPolicy policy={},
    double cflFraction=0.8,double tolerance=1e-9,double volumeTolerance=1e-12,
    PressureInterface* solver=nullptr) {
    return retryStep(one.time(),requested,[&](double h){return advancePressureClosedLoop(one,zero,h,guess,
        pressureScale,flowScale,cflFraction,tolerance,volumeTolerance,solver);},policy);
}
} // namespace eon::cardio1d
