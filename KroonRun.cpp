#include "eoncardio1d/Kroon.hpp"
#include "PressureRun.hpp"
#include "RunOutput.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace eon::cardio1d::kroon {
namespace {
using std::size_t;
namespace fs=std::filesystem;

using eon::cardio1d::detail::output;
using Norm=eon::cardio1d::detail::CycleNorm;
const eon::cardio1d::detail::PressureInput input{"Kroon"};

std::vector<Vessel> readNetwork(const YAML::Node& list) {
    if (!list.IsSequence() || !list.size() || list.size()>200000)
        throw std::invalid_argument("Kroon expected network sequence");
    std::vector<Vessel> result;
    for (const auto& v : list) {
        input.keys(v,"network",{"label","sn","tn","L","Rp","Rd","h0","E","M","wk3"});
        auto label=v["label"].as<std::string>();
        if (label.empty() || label.size()>128 ||
            label.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")
            !=std::string::npos)
            throw std::invalid_argument("Kroon expected a simple label");
        Vessel vessel{label,v["sn"].as<int>(),v["tn"].as<int>(),v["L"].as<double>(),
                      v["Rp"].as<double>(),v["Rd"].as<double>(),v["h0"].as<double>(),
                      v["E"].as<double>(),static_cast<size_t>(input.count(v,"M",0,200000)),std::nullopt};
        if (const auto wk=v["wk3"]) {
            input.keys(wk,"wk3",{"Z","R","C"});
            vessel.load=Load{wk["Z"].as<double>(),wk["R"].as<double>(),wk["C"].as<double>()};
        }
        result.push_back(std::move(vessel));
    }
    return result;
}

struct Cycle {
    double junction=0., load=0., mass=0., momentum=0., rate=0., defect=0., input=0., distal=0.;
    double minArea=std::numeric_limits<double>::infinity();
    int most=0;
    long long iterations=0;
    void add(Audit a, double q, double dt) {
        junction=std::max(junction,a.junction);
        load=std::max(load,a.load);
        mass=std::max(mass,a.mass);
        momentum=std::max(momentum,a.momentum);
        rate=std::max(rate,std::abs(a.inventoryRate));
        minArea=std::min(minArea,a.minimumAreaRatio);
        defect+=a.inventoryRate*dt;
        input+=q*dt;
        distal+=a.distalFlow*dt;
        most=std::max(most,a.iterations);
        iterations+=a.iterations;
    }
};
} // namespace

int run(const YAML::Node& config) {
    input.keys(config,"case",{"project_name","outputDir","solver","blood","kroon","network"});
    const auto solver=config["solver"], blood=config["blood"], k=config["kroon"];
    input.keys(solver,"solver",{"scheme","Period","steps_per_cycle","max_cycles","min_cycles",
                          "cycle_tolerance","mass","momentum","write_interior",
                          "pressure_rms_floor","flow_rms_floor"});
    input.keys(blood,"blood",{"rho","mu","sigma"});
    input.keys(k,"kroon",{"inlet_node","inflow","initial_pressure","venous_pressure",
                    "p0","p1","p2","beta1","beta2"});
    const int steps=input.count(solver,"steps_per_cycle",1000,1000000);
    const int limit=input.count(solver,"max_cycles",40,100000);
    const int minimum=input.count(solver,"min_cycles",1,limit);
    const double tolerance=configValue<double>(solver,"cycle_tolerance",1.e-3,"solver");
    if (tolerance<0. || !std::isfinite(tolerance) || (limit==1 && tolerance!=0.))
        throw std::invalid_argument("Kroon invalid cycle tolerance or too few cycles");
    const auto minimumEnergy=[&](const char* key) {
        const long double floor=configValue<double>(solver,key,0.,"solver");
        const long double energy=(steps+1)*floor*floor;
        if (floor<0. || !std::isfinite(energy) || (floor>0. && energy==0.))
            throw std::invalid_argument(std::string("Kroon invalid ")+key);
        return energy;
    };
    const auto pFloor=minimumEnergy("pressure_rms_floor"), qFloor=minimumEnergy("flow_rms_floor");
    Settings s;
    auto& m=s.material;
    m.rho=blood["rho"].as<double>();
    m.viscosity=blood["mu"].as<double>();
    m.poisson=blood["sigma"].as<double>();
    m.period=solver["Period"].as<double>();
    m.p0=configValue<double>(k,"p0",m.p0,"kroon");
    m.p1=configValue<double>(k,"p1",m.p1,"kroon");
    m.p2=configValue<double>(k,"p2",m.p2,"kroon");
    m.beta1=configValue<double>(k,"beta1",m.beta1,"kroon");
    m.beta2=configValue<double>(k,"beta2",m.beta2,"kroon");
    s.dt=m.period/steps;
    s.initialPressure=k["initial_pressure"].as<double>();
    s.venousPressure=configValue<double>(k,"venous_pressure",0.,"kroon");
    const auto mass=configValue<std::string>(solver,"mass","pressure","solver");
    if (mass=="area") s.mass=Mass::area;
    else if (mass!="pressure") throw std::invalid_argument("Kroon mass must be pressure or area");
    const auto momentum=configValue<std::string>(solver,"momentum","lagged","solver");
    if (momentum=="implicit") s.momentum=Momentum::implicit;
    else if (momentum!="lagged") throw std::invalid_argument("Kroon momentum must be lagged or implicit");
    const auto q=input.periodic(k["inflow"],steps);
    const auto vessels=readNetwork(config["network"]);
    Network graph(s,vessels,k["inlet_node"].as<int>());
    const auto stations=graph.stations();
    const auto caps=graph.capacitors();
    const size_t n=stations.size(), nc=caps.size();
    if (size_t(steps+1)>20000000/n)
        throw std::length_error("Kroon cycle history exceeds 20 million station samples");
    const bool interior=configValue<bool>(solver,"write_interior",false,"solver");
    // One period in memory. Compare before overwriting the previous sample.
    std::vector<Sample> cycle((steps+1)*n);
    std::vector<double> capacitor((steps+1)*nc);
    RunFiles files;
    const auto dir=files.stage(configValue<std::string>(config,"outputDir","results-kroon","case"));
    auto history=output(dir,"cycles.csv");
    history<<"cycle,p_rel_l2,q_rel_l2,p_station,q_station,junction_max_m3_s,wk3_max_m3_s,"
              "mass_max_m3_s,momentum_max_Pa,inventory_max_m3_s,inventory_integral_m3,"
              "inlet_m3,distal_m3,min_area_ratio,max_iterations,mean_iterations,"
              "p_stop,q_stop,p_stop_station,q_stop_station\n";
    std::cout<<"Kroon "<<mass<<" "<<momentum<<", "<<vessels.size()<<" vessels, "<<graph.nodeCount()
             <<" pressure nodes, "<<nc<<" WK3 loads, dt="<<s.dt<<" s\n";
    for (int c=1; c<=limit; ++c) {
        Cycle sums;
        std::vector<Norm> pNorm(n),qNorm(n);
        for (int j=0; j<=steps; ++j) {
            if (j) {
                try { sums.add(graph.advance(q[j]),q[j],s.dt); }
                catch (const std::exception& err) {
                    throw std::runtime_error("Kroon cycle "+std::to_string(c)+" step "+
                                             std::to_string(j)+": "+err.what());
                }
            }
            const auto values=graph.samples();
            for (size_t v=0; v<n; ++v) {
                auto& stored=cycle[j*n+v];
                if (c>1) {
                    pNorm[v].add(stored.p,values[v].p);
                    qNorm[v].add(stored.q,values[v].q);
                }
                stored=values[v];
            }
            for (size_t t=0; t<nc; ++t) capacitor[j*nc+t]=caps[t].pressure;
        }
        const auto worst=[](const std::vector<Norm>& norms, long double floor) {
            std::pair<double,size_t> result{};
            for (size_t i=0; i<norms.size(); ++i) {
                const double e=norms[i].value(floor);
                if (e>result.first) result={e,i};
            }
            return result;
        };
        const auto [ep,ip]=worst(pNorm,0.);
        const auto [eq,iq]=worst(qNorm,0.);
        const auto [stopP,jp]=pFloor==0. ? std::pair{ep,ip} : worst(pNorm,pFloor);
        const auto [stopQ,jq]=qFloor==0. ? std::pair{eq,iq} : worst(qNorm,qFloor);
        history<<c<<',';
        if (c>1) history<<ep<<','<<eq<<','<<ip<<','<<iq;
        else history<<",,,";
        history<<','<<sums.junction<<','<<sums.load<<','<<sums.mass<<','<<sums.momentum
               <<','<<sums.rate<<','<<sums.defect<<','<<sums.input<<','<<sums.distal<<','
               <<sums.minArea<<','<<sums.most<<','<<double(sums.iterations)/steps<<',';
        if (c>1) history<<stopP<<','<<stopQ<<','<<jp<<','<<jq;
        else history<<",,,";
        history<<'\n';
        if (c>1 && c>=minimum && std::max(stopP,stopQ)<tolerance) {
            std::cout<<"Converged at cycle "<<c<<", p="<<stopP<<", q="<<stopQ<<'\n';
            break;
        }
        if (c==limit && tolerance>0.) {
            std::ostringstream error;
            error<<"Kroon cycle tolerance not reached, p="<<stopP<<" at station "<<jp
                 <<", q="<<stopQ<<" at station "<<jq<<" ("
                 <<vessels[stations[jq].vessel].label<<", x="<<stations[jq].distance
                 <<" m, reference RMS "<<std::sqrt(qNorm[jq].ref/(steps+1))<<" m^3/s)";
            throw std::runtime_error(error.str());
        }
    }
    history.close();
    auto layout=output(dir,"stations.csv");
    layout<<"station,label,x_m\n";
    for (size_t j=0; j<n; ++j)
        layout<<j<<','<<vessels[stations[j].vessel].label<<','<<stations[j].distance<<'\n';
    layout.close();
    auto waves=output(dir,"waveforms.csv");
    auto distal=output(dir,"capacitors.csv");
    waves<<"phase,station,label,x_m,p_Pa,q_m3_s,area_m2\n";
    distal<<"phase,label,pc_Pa\n";
    for (int j=0; j<=steps; ++j) {
        const double phase=double(j)/steps;
        for (size_t v=0; v<n; ++v) {
            const auto& [id,x]=stations[v];
            if (!interior && x!=0. && x!=vessels[id].length) continue;
            const auto& value=cycle[j*n+v];
            waves<<phase<<','<<v<<','<<vessels[id].label<<','<<x<<','
                 <<value.p<<','<<value.q<<','<<value.area<<'\n';
        }
        for (size_t t=0; t<nc; ++t)
            distal<<phase<<','<<vessels[caps[t].vessel].label<<','<<capacitor[j*nc+t]<<'\n';
    }
    waves.close();
    distal.close();
    files.publish();
    return 0;
}

} // namespace eon::cardio1d::kroon
