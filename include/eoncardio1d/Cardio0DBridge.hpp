#pragma once
#include "ClosedLoop.hpp"
#include <eoncardio0d/cardio.hpp>
#include <numeric>
#include <exception>
#include <type_traits>
#include <optional>
#include <set>

namespace eon::cardio1d {
struct JunctionBinding { std::size_t port; std::string node0d; };

// Compatibility adapter for the existing EONCardio0D backward-Euler API.
// Ports bind to distinct algebraic Junction nodes (positive qsource injects
// blood into 0D). Reconstructing Network is intentional until 0D exposes a
// dynamic boundary API; no initial() call is made during trial evaluations.
class Cardio0DBridge {
    eon::cardio::Config config;
    std::vector<std::size_t> indices;
    std::vector<std::size_t> portIDs;
    eon::cardio::State accepted;
    std::optional<eon::cardio::State> pending;
    double acceptedTime=0, pendingTime=0;
    static double volumeOf(const eon::cardio::State& y) {
        return 1e-6*std::accumulate(y.v.begin(),y.v.end(),0.0);
    }
public:
    Cardio0DBridge(eon::cardio::Config cfg,const std::vector<PortInfo>& ports,
                   const std::vector<JunctionBinding>& bindings):config(std::move(cfg)) {
        using eon::cardio::Activation;
        if(config.rk4 || ports.empty() || ports.size()!=bindings.size())
            throw std::invalid_argument("0D bridge requires BE and one binding per 1D port");
        for(const auto& node:config.nodes)
            if(node.activation==Activation::pressure || node.qsource!=0)
                throw std::invalid_argument("closed 0D bridge cannot contain fixed pressure or external sources");
        std::set<std::size_t> used, usedPorts;
        for(const auto& p:ports) {
            if(!usedPorts.insert(p.node).second) throw std::invalid_argument("duplicate 1D port ID");
            const auto b=std::find_if(bindings.begin(),bindings.end(),[&](const auto& x){return x.port==p.node;});
            if(b==bindings.end()) throw std::invalid_argument("missing 0D binding");
            const auto node=std::find_if(config.nodes.begin(),config.nodes.end(),[&](const auto& n){return n.name==b->node0d;});
            if(node==config.nodes.end() || node->activation!=Activation::junction ||
               !used.insert(static_cast<std::size_t>(node-config.nodes.begin())).second)
                throw std::invalid_argument("0D binding must be a unique Junction");
            indices.push_back(static_cast<std::size_t>(node-config.nodes.begin())); portIDs.push_back(p.node);
        }
        accepted=eon::cardio::Network(config).initial();
    }
    double time() const noexcept {return acceptedTime;}
    double volume() const {return volumeOf(accepted);}
    const auto& state() const noexcept {return accepted;}
    const auto& ports() const noexcept {return portIDs;}
    bool hasTrial() const noexcept {return pending.has_value();}
    void rollback() noexcept {pending.reset();}
    void commit() {
        if(!pending) throw std::logic_error("no 0D trial to commit");
        commitPrepared();
    }
    void commitPrepared() noexcept {
        static_assert(std::is_nothrow_move_assignable_v<eon::cardio::State>);
        if(!pending) std::terminate();
        accepted=std::move(*pending); acceptedTime=pendingTime; pending.reset();
    }
    LumpedTrial trialStep(double dt,const Vector& flow1d) {
        rollback(); finiteVector(flow1d,indices.size());
        const double t=acceptedTime+dt;
        if(!std::isfinite(dt) || dt<=0 || !std::isfinite(t) || t<=acceptedTime)
            throw std::invalid_argument("invalid 0D trial step");
        auto trialConfig=config;
        double inward=0;
        for(std::size_t k=0;k<indices.size();++k) {
            trialConfig.nodes[indices[k]].qsource=flowToMlPerSecond(flow1d[k]);
            inward+=dt*flow1d[k];
        }
        auto y=eon::cardio::Network(std::move(trialConfig)).step(t,dt,accepted);
        LumpedTrial r{{},volume(),volumeOf(y),inward,0};
        for(auto index:indices) r.pressure.push_back(pressureToSI(y.p.at(index)));
        finiteVector(r.pressure,indices.size());
        r.residual=r.volumeAfter-r.volumeBefore-r.inwardVolume;
        if(!std::isfinite(r.residual)) throw std::runtime_error("invalid 0D mass balance");
        pending=std::move(y); pendingTime=t; return r;
    }
};
} // namespace eon::cardio1d
