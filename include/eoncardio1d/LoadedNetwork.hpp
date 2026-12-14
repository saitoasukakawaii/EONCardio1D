#pragma once
#include "CoupledNetwork.hpp"
#include "TerminalLoad.hpp"

namespace eon::cardio1d {
// All 1D terminal faces are explicit single-step characteristic solves.
// At fixed previous state and step size the reconstructed interior is fixed;
// each outlet pressure depends only on that outlet's prescribed flow. Use
// the exact characteristic tangent and exact held-flow RCR derivative.
// Always replay the converged candidate and audit the true residual.
struct Trial {StepResult step;std::vector<LoadTrial> loads;Vector flows;std::size_t iterations;std::size_t networkTrials=0;};
inline Trial advanceLoadedNetwork(CoupledNetwork& net,std::vector<Outlet>& loads,double dt,double input) {
    // Ordered loads correspond to the outlet entries in net.ports().
    const auto outlets=std::count_if(net.ports().begin(),net.ports().end(),[](const auto& p){return p.end==End::outlet;});
    if(loads.empty()||loads.size()!=static_cast<std::size_t>(outlets)||net.ports().size()!=loads.size()+1||
       !std::isfinite(input)||!std::isfinite(dt)||dt<=0||dt>net.maxDt())
        throw std::invalid_argument("invalid one-inlet loaded network step");
    for(const auto& l:loads){l.law.validate();if(!std::isfinite(l.pc)||!std::isfinite(l.q))throw std::invalid_argument("invalid load state");}
    const auto n=loads.size();Vector q;for(auto& l:loads)q.push_back(l.q);
    std::size_t evaluations=0;
    auto eval=[&](const Vector& x){
        ++evaluations;
        std::vector<PortCommand> commands;std::size_t k=0;
        for(const auto& p:net.ports())commands.push_back({p.node,Control::outflow,p.end==End::inlet?-input:x.at(k++)});
        Trial r{net.trialStep(dt,commands),{},x,0};
        for(std::size_t j=0;j<n;++j)r.loads.push_back(trialLoad(loads[j].law,loads[j].pc,x[j],dt));
        return r;
    };
    auto residual=[&](const Trial& r){Vector v;std::size_t k=0;for(std::size_t j=0;j<net.ports().size();++j)if(net.ports()[j].end==End::outlet)v.push_back(r.step.ports[j].meanPressure-r.loads[k++].pressure);return v;};
    auto norm=[](const Vector& r){double m=0;for(double x:r){if(!std::isfinite(x))throw std::runtime_error("nonfinite terminal residual");m=std::max(m,std::abs(x));}return m;};
    try {
        auto r=eval(q);auto f=residual(r);std::size_t it=0;
        for(;norm(f)>1e-5&&it<20;++it){
            Vector dq(n);std::size_t k=0;
            for(std::size_t j=0;j<net.ports().size();++j)if(net.ports()[j].end==End::outlet){
                const double tangent=r.step.ports[j].fluxState.dPressureDOutflow-r.loads[k].dPressureDFlow;
                if(!std::isfinite(tangent)||tangent>=0)throw std::runtime_error("invalid outlet tangent");
                dq[k]=-f[k]/tangent;++k;
            }
            bool accepted=false;const double old=norm(f);
            for(int ls=0;ls<20;++ls){auto candidate=q;for(std::size_t j=0;j<n;++j)candidate[j]+=std::ldexp(dq[j],-ls);
                try {auto trial=eval(candidate);auto next=residual(trial);if(norm(next)<old){q=std::move(candidate);r=std::move(trial);f=std::move(next);accepted=true;break;}}
                catch(const std::runtime_error&){}
            }
            if(!accepted)throw std::runtime_error("terminal Newton line search failed");
        }
        r=eval(q);r.iterations=it;r.networkTrials=evaluations;f=residual(r);
        if(norm(f)>1e-5||std::abs(r.step.volumeResidual)>1e-14)throw std::runtime_error("terminal closure failed");
        std::size_t k=0;for(std::size_t j=0;j<net.ports().size();++j)if(net.ports()[j].end==End::outlet){
            const auto& l=r.loads[k];const double volume=r.step.ports[j].outwardVolume;
            if(std::abs(volume-q[k]*dt)>1e-16||std::abs(volume-l.storageChange-l.distalVolume)>1e-16)
                throw std::runtime_error("terminal volume mismatch");++k;
        }
        net.commitPrepared();for(std::size_t j=0;j<n;++j){loads[j].pc=r.loads[j].nextPc;loads[j].q=q[j];}return r;
    }catch(...){net.rollback();throw;}
}
// The exact held-flow R/RCR response is affine in Q. Solve each impedance
// boundary directly inside the one-step FV boundary callback. Unlike the
// outer-Newton reference, this advances the entire 1D network just once.
// This equivalence holds for a single explicit CFL step only; do not use
// the frozen load intercept for a multi-substep macro-window.
inline Trial advanceLoadedNetworkDirect(CoupledNetwork& net,std::vector<Outlet>& loads,double dt,double input) {
    const auto outlets=std::count_if(net.ports().begin(),net.ports().end(),[](const auto& p){return p.end==End::outlet;});
    if(loads.empty()||loads.size()!=static_cast<std::size_t>(outlets)||net.ports().size()!=loads.size()+1||
       !std::isfinite(input)||!std::isfinite(dt)||dt<=0||dt>net.maxDt())
        throw std::invalid_argument("invalid direct loaded network step");
    std::vector<PortCommand> commands;commands.reserve(net.ports().size());
    std::size_t k=0;
    for(const auto& p:net.ports()) {
        if(p.end==End::inlet)commands.push_back({p.node,Control::outflow,-input});
        else {
            const auto& l=loads.at(k++);
            if(!std::isfinite(l.q))throw std::invalid_argument("invalid previous load flow");
            const auto affine=trialLoad(l.law,l.pc,0.,dt);
            commands.push_back({p.node,Control::impedance,affine.pressure,affine.dPressureDFlow});
        }
    }
    try {
        Trial r{net.trialStep(dt,commands),{},{},0,1};
        if(!std::isfinite(r.step.volumeResidual)||std::abs(r.step.volumeResidual)>1e-14||
           r.step.substeps!=1)throw std::runtime_error("direct terminal storage balance failed");
        r.loads.reserve(loads.size());r.flows.reserve(loads.size());k=0;
        for(std::size_t j=0;j<net.ports().size();++j) {
            const auto& p=net.ports()[j];const auto& port=r.step.ports.at(j);
            if(p.node!=port.node)throw std::logic_error("direct terminal port order changed");
            if(p.end==End::inlet) {
                if(std::abs(port.outwardVolume+input*dt)>1e-16)throw std::runtime_error("direct inlet transfer mismatch");
                continue;
            }
            const double q=port.fluxState.outflow;
            const auto l=trialLoad(loads[k].law,loads[k].pc,q,dt);
            const double pressureResidual=port.meanPressure-l.pressure;
            const double volume=port.outwardVolume;
            if(!std::isfinite(pressureResidual)||std::abs(pressureResidual)>1e-5||
               std::abs(volume-q*dt)>1e-16||std::abs(volume-l.storageChange-l.distalVolume)>1e-16)
                throw std::runtime_error("direct terminal closure failed");
            r.flows.push_back(q);r.loads.push_back(l);++k;
        }
        // All potentially throwing work above is complete before committing.
        net.commitPrepared();for(std::size_t j=0;j<loads.size();++j){loads[j].pc=r.loads[j].nextPc;loads[j].q=r.flows[j];}
        return r;
    }catch(...){net.rollback();throw;}
}
// Transactional multirate R/RCR: all allocating and numerical work occurs
// before publication. Outlet assignments are scalar value copies.
inline LocalStepResult advanceLoadedNetworkLocal(CoupledNetwork& net,std::vector<Outlet>& loads,
                                                  double dt,double input,double fraction=.5,
                                                  std::size_t maxTicks=1024) {
    try {
        auto r=net.trialLocalLoadedWindow(dt,input,loads,fraction,maxTicks);
        if(r.loads.size()!=loads.size())throw std::logic_error("local loaded result shape");
        net.commitPrepared();
        for(std::size_t j=0;j<loads.size();++j)loads[j]=r.loads[j].final;
        return r;
    }catch(...){net.rollback();throw;}
}
} // namespace eon::cardio1d
