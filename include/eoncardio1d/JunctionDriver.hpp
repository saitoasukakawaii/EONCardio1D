#pragma once
#include "ArteryNode.h"
#include "ConfigValue.h"
#include "JunctionRiemann.hpp"
#include "CuffWindow.hpp"

namespace eon::cardio1d::jrs {
struct NodeFlux {
    std::size_t node, vessel;
    bool split;
    double time, weight, q, referenceArea, head, common, drop, power, constraint;
};
// Install after specialized valve and stenosis registration. COUPLED marks
// reserved nodes so that no legacy total-head solve or correction can overwrite
// a sonic or discontinuous trace. This driver has no accepted-state history.
class Driver {
    struct EndPoint { Artery* v; bool start; double loss; std::size_t vessel; };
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
                job.ends.push_back({v,start,loss,std::size_t(id)+1});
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
    using Split = std::optional<Solution> (*)(std::span<const Ray>);
    void advance(double dt,Diagnostics& stats,double midpoint=0.,CuffWindow* window=nullptr,
                 Split split=nullptr,std::size_t* transmitted=nullptr,
                 std::vector<NodeFlux>* log=nullptr,bool passive=false) const {
        if (window) window->nodes.resize(jobs.size());
        for (std::size_t i=0;i<jobs.size();++i) {
          const auto& job=jobs[i];
          try {
            std::array<Ray,4> rays{};
            const auto n=job.ends.size();
            for (std::size_t j=0;j<n;++j) {
                const auto& [v,start,loss,vessel]=job.ends[j];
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
            const std::span<const Ray> input{rays.data(),n};
            const auto candidate=split ? split(input) : std::nullopt;
            const auto result=candidate ? *candidate : solve(input);
            if(passive || log){
                long double net=0.,scale=0.;
                for(std::size_t j=0;j<n;++j) {
                    const auto &r=rays[j];
                    const auto &x=result.face[j];
                    const double head=r.tube.pressure(x.area)+.5*r.tube.rho*x.velocity*x.velocity;
                    const double loss=r.loss+(x.q<0?r.inflowLoss:0.);
                    const double dp=(r.resistance+.5*r.tube.rho*loss*std::abs(x.q)/(r.area*r.area))*x.q;
                    const double constraint=(x.wave==Wave::incident || x.wave==Wave::sonic)
                        ? (result.head-head-dp)*x.q : 0.;
                    net+=head*x.q;
                    scale+=std::abs(head*x.q);
                    if(log)log->push_back({job.id,job.ends[j].vessel,bool(candidate),midpoint,dt,x.q,
                                          r.area,head,result.head,dp,dp*x.q,constraint});
                }
                if(passive && (!std::isfinite(net) || net>1.e-10+1.e-10*scale))
                    throw std::domain_error("junction creates mechanical energy");
            }
            if(candidate && transmitted) ++*transmitted;
            auto* node=window?&window->nodes[i]:nullptr;
            if (node) {
                node->id=job.id; node->degree=n;
                node->lastMidpoint=midpoint; node->lastHeadPa=result.head;
            }
            const auto countNode=[&](Diagnostics& d) {
                ++d.solves;
                d.maxImbalance=std::max(d.maxImbalance,std::abs(result.imbalance));
                d.dissipatedWork+=dt*result.dissipatedPower;
                d.constraintWork+=dt*result.constraintPower;
            };
            countNode(stats);
            if (node) countNode(node->stats);
            for (std::size_t j=0;j<n;++j) {
                const auto& [v,start,loss,vessel]=job.ends[j];
                const auto& x=result.face[j];
                if (dt*(std::abs(x.velocity)+x.speed)>v->dx*(1.+1e-12))
                    throw std::runtime_error("face CFL exceeded, reduce time step");
                const double index=std::abs(x.index());
                const double initial=rays[j].velocity/rays[j].tube.c(rays[j].area);
                const auto countFace=[&](Diagnostics& d) {
                    d.twoIncoming+=initial < -1.;
                    d.twoOutgoing+=initial > 1.;
                    d.shocks+=x.wave==Wave::shock;
                    d.fans+=x.wave==Wave::rarefaction;
                    d.sonic+=x.wave==Wave::sonic;
                    d.incident+=x.wave==Wave::incident;
                    d.supercritical+=index>1.+1e-9;
                    d.maxIndex=std::max(d.maxIndex,index);
                };
                countFace(stats);
                if (node) {
                    countFace(node->stats);
                    if (x.wave==Wave::shock) {
                        const auto& r=rays[j];
                        const double jump=r.tube.pressure(x.area)-r.tube.pressure(r.area);
                        if (jump>node->peakPa) {
                            node->peakPa=jump; node->peakTime=midpoint;
                            node->peakVessel=vessel; node->peakAtStart=start;
                            node->peakSpeed=x.waveSpeed;
                        }
                    }
                }
                if (start) { v->A0Star=x.area; v->Q0Star=x.q; }
                else { v->AMStar=x.area; v->QMStar=-x.q; }
            }
          } catch (const std::exception& e) {
              throw std::runtime_error("JRS node "+std::to_string(job.id)+": "+e.what());
          }
        }
    }
};
} // namespace eon::cardio1d::jrs
