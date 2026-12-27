#pragma once
#include "ArteryNode.h"
#include "Microcirculation.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>

namespace eon::cardio1d {

// Ordinary 1D solver. Existing WK3, resistance and periodic ST keep their
// original step routines. outletType: micro uses the native one-port laws.
class OutletDriver {
    struct OutletState {
        Artery& v;
        std::size_t node;
        NodeBase::BoundaryType kind;
        std::optional<micro::Load> load;
        std::optional<micro::Bed> tree;
        std::optional<regulation::Controller> control;
        double referenceR=0.,resistance=0.,initialResistance=0.;
        std::vector<double> referenceY;

        double pressure(double area) const {
            return v.getPressure(area,v.A0Interface.back(),v.betaInterface.back(),v.Pext.back(),v.Pdiastole);
        }
        void solve(double dt) {
            PortCommand command{};
            if(load) command=load->command(node,dt);
            else {
                const double y=tree->current().aa;
                command={node,Control::impedance,-tree->bias().a/y,1./y};
            }
            const auto f=solveImpedancePort(End::outlet,command.value,command.impedance,
                v.cellAr_hat.back(),v.cellQr_hat.back(),v.rho,
                [&](double a){return v.characteristic(a,v.M);},
                [&](double a){return v.getWaveSpeed(a,v.A0Interface.back(),v.betaInterface.back(),v.rho);},
                [&](double a){return pressure(a);});
            v.AMStar=f.area;
            v.QMStar=f.outflow;
#ifdef USE_TRANSPORT
            v.PsiMStar=v.cellPsir_hat[v.M-2];
#endif
        }
        void refresh(double dt) {
            const auto& beat=control->beat();
            if(tree) {
                tree->prepareRegulation(beat,dt);
            } else if(load) {
                load->regulate(beat.resistanceRatio());
                resistance=load->resistance();
            } else {
                const double r=referenceR*beat.resistanceRatio();
                if(!micro::positive(r)) throw std::runtime_error("invalid regulated outlet resistance");
                if(kind==NodeBase::WINDKESSEL) {
                    v.R2=r;
                    resistance=v.R_TOT=v.R1+r;
                } else if(kind==NodeBase::RESISTANCE) {
                    resistance=v.R_TOT=v.R1=r;
                } else {
                    // Legacy FFTW ST exposes only its periodic admittance.
                    // Apply a uniform gain without overwriting pL or its output file.
                    for(std::size_t i=0;i<referenceY.size();++i)
                        v.tree->yy[i]=referenceY[i]/beat.resistanceRatio();
                    resistance=r;
                }
            }
        }
    };
    std::vector<OutletState> outlets;
    bool native=false;
    std::ofstream log;
public:
    static void bind(const YAML::Node& network,std::vector<NetNode>& nodes,Options& options) {
        for(auto& n:nodes) if(n.nodeType==NodeBase::OUTLET) {
            const auto spec=network[n.fatherArteries.front()];
            if(spec["outletType"].as<std::string>()!="micro") continue;
            const auto b=spec["load"];
            if(!b.IsMap() || b["vein"] || b["type"].as<std::string>()=="pairedTree")
                throw std::invalid_argument("outletType: micro needs a single-ended load; use eon-micro for paired beds");
            if(b["type"].as<std::string>()=="singleTree") options.fixDt=true;
            n.boundaryType=NodeBase::COUPLED;
        }
    }
    OutletDriver(const YAML::Node& cfg,const std::vector<NetNode>& nodes,
                 const std::vector<Artery*>& vessels,const TimeInfo& time,const std::filesystem::path& dir) {
        const auto master=regulation::settings(cfg["regulation"]);
        for(std::size_t id=0;id<nodes.size();++id) {
            const auto& n=nodes[id];
            if(n.nodeType!=NodeBase::OUTLET) continue;
            const auto k=n.fatherArteries.front();
            const auto spec=cfg["network"][k];
            const bool coupled=n.boundaryType==NodeBase::COUPLED;
            const auto p=regulation::settings(spec["regulation"],master,true);
            if(!coupled && (!p.enabled || n.boundaryType==NodeBase::REFLECTION)) continue;
            auto& v=*vessels[k];
            auto& s=outlets.emplace_back(OutletState{v,id+1,n.boundaryType});
            double dcFlow=0.;
            if(coupled) {
                native=true;
                const auto b=spec["load"];
                const double pa=b["Pa0"].as<double>(),pv=b["Pout"].as<double>();
                if(b["type"].as<std::string>()=="singleTree") {
                    const auto g=micro::geometry(cfg,b);
                    const auto steps=std::size_t(time.tmstps)*time.cycles;
                    s.tree.emplace(id,id,micro::Tree(g),micro::Pair{pa,pv},time.dt,steps,
                                   p.enabled?std::optional<micro::Geometry>(g):std::nullopt,
                                   configValue(b,"compactHistory",p.enabled,"load"));
                    s.resistance=s.tree->resistance();
                } else {
                    s.load=micro::singleLoad(b,id,time.dt,pa);
                    s.resistance=s.load->resistance();
                }
                dcFlow=(pa-pv)/s.resistance;
            } else if(n.boundaryType==NodeBase::STRUCTURETREE) {
                s.referenceY=v.tree->yy;
                const double conversion=time.dt*v.q_cgs/v.Lr3_cgs * (1.e4/v.rho/v.g_cgs/v.Lr_cgs)*v.q_cgs*1.e-6;
                s.resistance=s.referenceR=1./(conversion*std::accumulate(s.referenceY.begin(),s.referenceY.end(),0.));
            } else {
                s.referenceR=n.boundaryType==NodeBase::WINDKESSEL?v.R2:v.R_TOT;
                s.resistance=v.R_TOT;
            }
            if(!p.enabled) continue;
            if(!micro::positive(s.resistance)) throw std::invalid_argument("invalid outlet reference resistance");
            s.initialResistance=s.resistance;
            s.control.emplace(p,time.Period,dcFlow);
            if(!log.is_open()) {
                log.exceptions(std::ios::badbit|std::ios::failbit);
                log.open(dir / "regulation.csv");
                regulation::writeHeader(log);
            }
            regulation::describe(std::cout,s.node,*s.control,time.FinalTime);
        }
        if(master.enabled && !log.is_open()) std::cout<<"Regulation: no active peripheral outlets\n";
    }
    bool hasNative() const {return native;}
    // Both native loads and regulated WK outlets need accept() on each step.
    bool requiresHostStep() const {return !outlets.empty();}
    void solve(double dt) {
        for(auto& s:outlets) if(s.load||s.tree) s.solve(dt);
    }
    void accept(const TimeInfo& time) {
        for(auto& s:outlets) {
            const auto& v=s.v;
            const double pressure=s.pressure(v.AMStar);
            if(s.load) for(auto& section:s.load->sections) section.advance(time.dt,v.QMStar);
            if(s.tree) s.tree->prepare({v.QMStar,0.});
            const bool complete=s.control && s.control->observe(time.tstart-time.dt,time.tstart,v.QMStar,pressure);
            if(complete && s.control->beat().updated) s.refresh(time.dt);
            if(s.tree) {
                s.tree->record({pressure,0.});
                s.resistance=s.tree->resistance();
            }
            if(complete) regulation::writeBeat(log,s.node,*s.control,s.resistance,s.initialResistance);
        }
    }
    void finish() {if(log.is_open()) log.close();}
};
} // namespace eon::cardio1d
