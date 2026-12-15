#pragma once
#include "ArteryNode.h"
#include "ConfigValue.h"
#include "JunctionRiemann.hpp"
#include "JunctionDiagnostics.hpp"

namespace eon::cardio1d::jrs {
// Install after specialized valve and stenosis registration. COUPLED marks
// reserved nodes so that no legacy total-head solve or correction can overwrite
// a sonic or discontinuous trace. This driver has no accepted-state history.
class Driver {
    struct EndPoint { Artery* v; bool start; double loss; };
    struct Node {
        std::size_t id;
        std::vector<EndPoint> ends;
        double expansion;
    };
    std::vector<Node> jobs;
public:
    Driver(const YAML::Node& cfg,const std::vector<Artery*>& vessels,std::vector<NetNode>& nodes) {
        const auto solver=cfg["solver"];
        const bool all=configValue(solver,"junctionRiemann",false,"solver");
        const double expansion=configValue(solver,"junctionExpansion",0.,"solver");
        if (!(expansion>=0. && std::isfinite(expansion)))
            throw std::invalid_argument("invalid junctionExpansion multiplier");
        for (std::size_t k=0;k<nodes.size();++k) {
            auto& n=nodes[k];
            if (n.nodeType==NodeBase::INLET || n.nodeType==NodeBase::OUTLET ||
                n.boundaryType==NodeBase::STENOSIS || n.boundaryType==NodeBase::COUPLED) continue;
            Node job{k+1,{},expansion};
            bool enabled=all || n.nodeType==NodeBase::CONFLUENCE;
            auto add=[&](int id,bool start) {
                auto* v=vessels.at(id);
                const double loss=configValue(cfg["network"][id],start?"loss_proximal":"loss_distal",0.,v->name);
                if (!(loss>=0. && std::isfinite(loss))) throw std::invalid_argument("invalid junction loss");
                enabled=enabled || v->isCuff() || loss>0. || expansion>0.;
                job.ends.push_back({v,start,loss});
            };
            for (int id:n.fatherArteries) add(id,false);
            for (int id:n.daughterArteries) add(id,true);
            if (!enabled) continue;
#ifdef USE_TRANSPORT
            throw std::invalid_argument("JRS does not resolve scalar transport");
#endif
            if (job.ends.size()<2 || job.ends.size()>4)
                throw std::invalid_argument("JRS: unsupported degree");
            for (const auto& e:job.ends) if (e.v->visco)
                throw std::invalid_argument("JRS requires elastic segments");
            jobs.push_back(std::move(job));
            n.boundaryType=NodeBase::COUPLED;
        }
    }
    bool enabled() const {return !jobs.empty();}
    void advance(double dt,Diagnostics& stats) const {
        for (const auto& job:jobs) try {
            std::array<Ray,4> rays{};
            const auto n=job.ends.size();
            for (std::size_t j=0;j<n;++j) {
                auto [v,start,loss]=job.ends[j];
                const int k=start?0:v->M-1,f=start?0:v->M;
                const double a=start?v->cellAl_hat[k]:v->cellAr_hat[k];
                const double q=start?v->cellQl_hat[k]:-v->cellQr_hat[k];
                const auto law=v->isCuff()?Law::cuff:v->isVein()?Law::vein:Law::artery;
                rays[j]={{law,v->A0Interface[f],v->betaInterface[f],v->rho,
                        v->Pext[k]+(v->isVein()?0.:v->Pdiastole),v->cuff},a,q/a,start?v->R_proximal:v->R_distal,loss};
            }
            // Borda-Carnot expansion loss. Freeze the two interior areas
            // during the Riemann solve; charge the small side only on inflow.
            if (n==2 && job.expansion>0.) {
                const int small=rays[0].area<rays[1].area?0:1;
                rays[small].inflowLoss=job.expansion*std::pow(1.-rays[small].area/rays[1-small].area,2);
            }
            const auto result=solve({rays.data(),n});
            ++stats.solves;
            stats.maxImbalance=std::max(stats.maxImbalance,std::abs(result.imbalance));
            stats.dissipatedWork+=dt*result.dissipatedPower;
            stats.constraintWork+=dt*result.constraintPower;
            for (std::size_t j=0;j<n;++j) {
                auto [v,start,loss]=job.ends[j];
                const auto& x=result.face[j];
                if (dt*(std::abs(x.velocity)+x.speed)>v->dx*(1.+1e-12))
                    throw std::runtime_error("face CFL exceeded, reduce time step");
                const double index=std::abs(x.index());
                const double initial=rays[j].velocity/rays[j].tube.c(rays[j].area);
                stats.twoIncoming+=initial < -1.;
                stats.twoOutgoing+=initial > 1.;
                stats.shocks+=x.wave==Wave::shock;
                stats.fans+=x.wave==Wave::rarefaction;
                stats.sonic+=x.wave==Wave::sonic;
                stats.incident+=x.wave==Wave::incident;
                stats.supercritical+=index>1.+1e-9;
                stats.maxIndex=std::max(stats.maxIndex,index);
                if (start) { v->A0Star=x.area; v->Q0Star=x.q; }
                else { v->AMStar=x.area; v->QMStar=-x.q; }
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("JRS node "+std::to_string(job.id)+": "+e.what());
        }
    }
};
} // namespace eon::cardio1d::jrs
