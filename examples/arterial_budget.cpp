// Re-run an ordinary native arterial case with online balance diagnostics.
// No changes to the solver, outlet history, output cadence or trial states.
#include "ConfigValue.h"
#include "RunOutput.h"
#include "VesselPlan.h"
#include "checkInfo.h"
#include "eoncardio1d/ArterialBudget.hpp"
#include "eoncardio1d/JunctionDriver.hpp"
#include <climits>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <set>

namespace {
namespace fs=std::filesystem;
using namespace eon::cardio1d::budget;
using Real=long double;

// Use the same period closure as the main driver, including the decimal
// roundoff tolerance and the adaptive CFL startup in VesselPlan.
TimeInfo timeGrid(const YAML::Node& solver) {
    TimeInfo t{};
    t.Period=configValue(solver,"Period",1.,"solver");
    t.CFL=configValue(solver,"Ccfl",.9,"solver");
    t.cycles=configValue(solver,"cycles",4,"solver");
    t.FinalTime=t.Period*t.cycles;
    if (!(t.Period>0. && t.CFL>0. && t.CFL<=1. && t.cycles>0 &&
          std::isfinite(t.FinalTime)) || (solver["dt"] && solver["nsteps"]))
        throw std::invalid_argument("Invalid Period, Ccfl, cycles or conflicting step settings");
    t.tmstps=configValue(solver,"nsteps",1,"solver");
    if (solver["dt"]) {
        const double cap=configValue(solver,"dt",0.,"solver");
        if (!(cap>0.) || !std::isfinite(cap)) throw std::invalid_argument("Invalid dt");
        const double n=t.Period/cap, rounded=std::round(n);
        const double count=std::abs(n-rounded)<=8.*std::numeric_limits<double>::epsilon()*n
                           ? rounded : std::ceil(n);
        if (!std::isfinite(count) || count>INT_MAX) throw std::invalid_argument("Invalid Period/dt");
        t.tmstps=std::max(1,static_cast<int>(count));
    }
    if (t.tmstps<1 || !(t.Period/t.tmstps>0.)) throw std::invalid_argument("Invalid nsteps");
    t.dt=t.Period/t.tmstps;
    return t;
}

void validate(const YAML::Node& cfg) {
    const auto net=cfg["network"], solver=cfg["solver"];
    if (!net.IsSequence() || !net.size() || net.size()>INT_MAX/2 || !solver.IsMap())
        throw std::invalid_argument("Expected nonempty network and solver mapping");
    for (const char* section:{"tuneWindKessel","Cuff","Pressurization","venousValves",
                             "dissection","kroon","reymond"})
        if (cfg[section]) throw std::invalid_argument(std::string("Unsupported section ")+section);
    if (configValue(cfg,"testCase",std::string("default"),"case")!="default" ||
        configValue(solver,"scheme",std::string("legacy"),"solver")!="legacy" ||
        solver["outputSamples"] || solver["cuffMonitor"])
        throw std::invalid_argument("Use an ordinary legacy arterial case");
    std::set<std::string> labels;
    std::set<int> ids;
    for (const auto& v:net) {
        const auto label=v["label"].as<std::string>();
        if (label.empty() || !labels.insert(label).second || configValue(v,"pressurization",false,label))
            throw std::invalid_argument("Missing or duplicate label, or time-dependent external pressure");
        for (const auto* key:{"sn","tn"}) {
            const int id=v[key].as<int>();
            if (id<1 || id>2*static_cast<int>(net.size()))
                throw std::invalid_argument("Invalid node ID in "+label);
            ids.insert(id);
        }
        if (v["sn"].as<int>()==v["tn"].as<int>())
            throw std::invalid_argument("Self-loop in "+label);
    }
    if (*ids.rbegin()!=static_cast<int>(ids.size()))
        throw std::invalid_argument("Use consecutive node IDs starting at one");
#ifdef _OPENMP
    const auto setting=solver["OMP_NUM_THREADS"] ? solver["OMP_NUM_THREADS"] : cfg["OMP_NUM_THREADS"];
    const int threads=setting ? setting.as<int>() : omp_get_max_threads();
    if (threads<1) throw std::invalid_argument("Invalid OMP_NUM_THREADS");
    if (setting) omp_set_dynamic(0);
    omp_set_num_threads(std::min({threads,static_cast<int>(net.size()),omp_get_thread_limit()}));
#endif
}

void checkNodes(const std::vector<NetNode>& nodes, double period) {
    bool inlet=false, outlet=false;
    for (const auto& n:nodes) {
        if (n.nodeType==NodeBase::INLET) {
            inlet=true;
            if ((n.boundaryType!=NodeBase::FLOW && n.boundaryType!=NodeBase::VELOCITY &&
                 n.boundaryType!=NodeBase::PRESSURE && n.boundaryType!=NodeBase::AREA) ||
                n.profileData.size()!=2 || n.profileData.front().empty() ||
                n.profileData.front().front()!=0. || !n.increasingProfile)
                throw std::invalid_argument("Expected a monotone inlet time grid starting at zero");
            for (double t:n.profileData[0])
                if (!(t>=0. && t<=period*(1.+1.e-12)))
                    throw std::invalid_argument("Inlet time outside solver.Period");
        } else if (n.nodeType==NodeBase::OUTLET) {
            outlet=true;
            if (n.boundaryType!=NodeBase::WINDKESSEL && n.boundaryType!=NodeBase::RESISTANCE &&
                n.boundaryType!=NodeBase::REFLECTION)
                throw std::invalid_argument("Expected a wk3, resistance or reflection outlet");
        } else if (n.boundaryType!=NodeBase::NONE && n.boundaryType!=NodeBase::STENOSIS)
            throw std::invalid_argument("Expected lossless or stenotic junctions");
    }
    if (!inlet || !outlet) throw std::invalid_argument("Expected an inlet and an outlet");
}

std::ofstream output(const fs::path& file, const char* columns) {
    std::ofstream stream;
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    stream.open(file);
    stream << std::setprecision(std::numeric_limits<Real>::max_digits10) << columns << '\n';
    return stream;
}

void row(std::ofstream& stream, std::initializer_list<Real> data) {
    for (const auto x:data) {
        if (!std::isfinite(x)) throw std::domain_error("Nonfinite cycle integral");
        stream << ',' << x;
    }
    stream << '\n';
}

struct Total {
    Real inlet=0., outlet=0., connections=0., stenoses=0.;
    double maxFlowError=0., maxHeadSpread=0.;
};

class Observer {
    const std::vector<Artery*>& arteries;
    const std::vector<NetNode>& nodes;
    std::vector<Vessel> vessels;
    std::vector<std::optional<Lesion>> lesions;
    std::ofstream branches, losses, system;
    Real duration=0.;
    std::size_t steps=0;
    Total sum;

    void nodeStep(std::size_t id, double dt) {
        const auto& n=nodes[id];
        if (n.nodeType==NodeBase::INLET) {
            sum.inlet+=dt*vessels[n.daughterArteries[0]].inlet.power();
            return;
        }
        if (n.nodeType==NodeBase::OUTLET) {
            sum.outlet+=dt*vessels[n.fatherArteries[0]].outlet.power();
            return;
        }
        double q=0., power=0.;
        const auto up=vessels[n.fatherArteries[0]].outlet;
        double low=up.head, high=up.head;
        auto add=[&](Face f, double sign) {
            q+=sign*f.q;
            power+=sign*f.power();
            low=std::min(low,f.head);
            high=std::max(high,f.head);
        };
        for (int i:n.fatherArteries) add(vessels[i].outlet,1.);
        for (int i:n.daughterArteries) add(vessels[i].inlet,-1.);
        sum.maxFlowError=std::max(sum.maxFlowError,std::abs(q));
        if (auto& l=lesions[id]) {
            l->step(up,vessels[n.daughterArteries[0]].inlet,dt);
            sum.stenoses+=dt*power;
        } else {
            sum.maxHeadSpread=std::max(sum.maxHeadSpread,high-low);
            sum.connections+=dt*power;
        }
    }

    void report(int cycle) {
        Real stored=0., friction=0., defects=0., linear=0., quadratic=0., inertia=0., be=0.;
        for (std::size_t i=0;i<vessels.size();++i) {
            auto& v=vessels[i];
            const double end=energy(*arteries[i]), delta=end-v.startEnergy;
            const double impulse=v.previous.impulse-v.startImpulse;
            const Real defect=v.work-delta-v.dissipation;
            branches << cycle << ',' << i;
            row(branches,{v.head/duration,impulse/duration,v.drag/duration,
                          (v.head-impulse-v.drag)/duration,v.absoluteDefect/duration,
                          v.work,v.startEnergy,end,v.dissipation,defect});
            stored+=delta;
            friction+=v.dissipation;
            defects+=defect;
            v.reset(end);
        }
        for (std::size_t i=0;i<lesions.size();++i) {
            if (!lesions[i]) continue;
            auto& l=*lesions[i];
            losses << cycle << ',' << i+1;
            row(losses,{l.initial,l.previous,l.peakDrop,l.peakError,l.work,l.viscous,l.separation,
                        l.storage(),l.backwardEuler,l.work-l.viscous-l.separation-l.storage()-l.backwardEuler});
            linear+=l.viscous;
            quadratic+=l.separation;
            inertia+=l.storage();
            be+=l.backwardEuler;
            l.reset();
        }
        system << cycle << ',' << steps;
        row(system,{duration,sum.inlet,sum.outlet,stored,friction,sum.connections,sum.stenoses,
                    linear,quadratic,inertia,be,defects,
                    sum.inlet-sum.outlet-stored-friction-linear-quadratic-inertia-be,
                    sum.maxFlowError,sum.maxHeadSpread});
        sum={};
        duration=0.;
        steps=0;
    }

public:
    Observer(const std::vector<Artery*>& view, const std::vector<NetNode>& graph, const fs::path& folder)
        :arteries(view),nodes(graph),lesions(graph.size()),
         branches(output(folder/"vessels.csv",
            "cycle,vessel,head_drop_Pa,acceleration_Pa,drag_Pa,momentum_residual_Pa,momentum_L1_Pa,"
            "work_J,E_start_J,E_end_J,friction_J,energy_residual_J")),
         losses(output(folder/"stenoses.csv",
            "cycle,node,Q_start_m3_s,Q_end_m3_s,max_drop_Pa,max_error_Pa,work_J,viscous_J,"
            "separation_J,storage_J,backward_euler_J,residual_J")),
         system(output(folder/"network.csv",
            "cycle,steps,T_s,inlet_J,outlet_J,vessel_storage_J,friction_J,junctions_J,stenoses_J,"
            "viscous_J,separation_J,inertial_storage_J,backward_euler_J,vessel_residual_J,"
            "energy_residual_J,max_flow_jump_m3_s,max_head_spread_Pa")) {
        for (const auto* v:view) vessels.emplace_back(*v);
        for (std::size_t i=0;i<nodes.size();++i) {
            const auto& n=nodes[i];
            if (n.boundaryType==NodeBase::STENOSIS)
                lesions[i].emplace(n.coef1,n.coef2,n.coef3,n.Qold);
        }
    }
    void observe(const TimeInfo& t, bool complete) {
        for (std::size_t i=0;i<vessels.size();++i) vessels[i].step(*arteries[i],t.dt);
        for (std::size_t i=0;i<nodes.size();++i) nodeStep(i,t.dt);
        duration+=t.dt;
        ++steps;
        if (complete) report(t.cycle);
    }
    void close() {
        if (steps) throw std::logic_error("Incomplete period in arterial budget");
        branches.close();
        losses.close();
        system.close();
    }
};
} // namespace

int main(int argc, char** argv) try {
    if (argc!=3) throw std::invalid_argument("Usage: eon-budget case.yaml NEW_DIRECTORY");
    const YAML::Node cfg=YAML::LoadFile(argv[1]);
    validate(cfg);
    const auto net=cfg["network"], solver=cfg["solver"];
    auto t=timeGrid(solver);
    Options option{};
    option.fixDt=solver["nsteps"] || solver["dt"];
    std::vector<NetNode> nodes;
    makeTopology(net,nodes);
    setInletOutletType(net,nodes,option);
    setJunctionsType(cfg,nodes);
    checkNodes(nodes,t.Period);
    const fs::path dest=argv[2];
    if (!fs::create_directories(dest))
        throw std::invalid_argument("Supply a new output directory");
    RunFiles files;
    const auto folder=files.stage(dest);
    if (!checkVessels(cfg,nodes,(folder/"vesselInfo.log").string()))
        throw std::invalid_argument("Invalid vessel configuration");
    VesselPlan plan(cfg);
    const auto& view=plan.view();
    for (const auto* v:view)
        if (v->isCuff() || v->isVein() || v->visco || v->womersley)
            throw std::invalid_argument("Budget requires elastic arteries with steady wall drag");
    for (const auto& n:nodes) {
        if (n.boundaryType!=NodeBase::PRESSURE && n.boundaryType!=NodeBase::AREA) continue;
        auto& v=*view[n.daughterArteries.front()];
        for (double value:n.profileData[1]) {
            const double area=n.boundaryType==NodeBase::AREA ? value :
                v.getAfromP(value,v.A0Interface.front(),v.betaInterface.front(),v.Pext.front(),v.Pdiastole);
            if (!(area>0.) || !std::isfinite(area))
                throw std::invalid_argument("Invalid pressure or area at inlet");
        }
    }
    initialOutlet(net,plan.data(),nodes,t);
    eon::cardio1d::jrs::Driver jrs(cfg,view,nodes);
    if (jrs.enabled()) throw std::invalid_argument("Budget requires characteristic junctions");
    CycleOutput cycles(view,folder);
    Observer budget(view,nodes,folder);
    while (t.cycle<t.cycles) {
        const bool complete=plan.advanceClock(t,option.fixDt);
        plan.advanceOneStep(t,nodes);
        cycles.add(view,t,complete);
        budget.observe(t,complete);
        if (complete && t.cycle<t.cycles && view.front()->trackC0D)
            for (auto* v:view) v->updateC0D();
    }
    budget.close();
    cycles.finish();
    files.publish();
    return 0;
} catch (const std::exception& e) {
    std::cerr << "eon-budget: " << e.what() << '\n';
    return 1;
}
