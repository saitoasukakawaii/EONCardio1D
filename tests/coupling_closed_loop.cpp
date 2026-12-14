#include <eoncardio1d/Cardio0DBridge.hpp>
#include <yaml-cpp/yaml.h>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
using namespace eon::cardio1d;
using namespace eon::cardio;
// Synthetic topology/numerics benchmark, not a published physiological model.
Config closedConfig() {
    Config c;
    auto storage=[&](std::string name,double p,double elastance,Activation act=Activation::passive,double active=0.) {
        Node n; n.name=std::move(name); n.ep=elastance;n.ea=active;n.activation=act;n.vinit=p/elastance+20.;n.v0=20.;
        c.nodes.push_back(n);
    };
    auto junction=[&](std::string name){Node n;n.name=std::move(name);n.activation=Activation::junction;c.nodes.push_back(n);};
    auto resistor=[&](std::string name,std::string a,std::string b,double R,bool valve=false){Branch e;e.name=name;e.from=a;e.to=b;e.r=R;e.valve=valve;c.branches.push_back(e);};
    storage("LA",8.,0.15,Activation::atrium,0.1);storage("LV",8.,0.12,Activation::ventricle,1.5);
    storage("RA",5.,0.12,Activation::atrium,0.08);storage("RV",5.,0.10,Activation::ventricle,0.5);
    storage("AO",pressureToMmHg(10000.),0.8);storage("PA",15.,0.2);
    storage("BED",pressureToMmHg(10000.),0.3);storage("SV",pressureToMmHg(1000.),0.1);
    for(auto name:{"Ain","Aout","Vin","Vout"}) junction(name);
    resistor("MV","LA","LV",0.03,true);resistor("AV","LV","AO",0.03,true);
    resistor("TV","RA","RV",0.03,true);resistor("PV","RV","PA",0.03,true);
    resistor("lung","PA","LA",0.15);resistor("aIn","AO","Ain",0.1);
    resistor("aOut","Aout","BED",0.1);resistor("micro","BED","SV",1.);
    resistor("vIn","SV","Vin",0.1);resistor("vOut","Vout","RA",0.1);
    return c;
}
int main(int argc,char** argv) try {
    bool parallel=false,localTime=false;
    std::string csv;
    for(int i=1;i<argc;++i) {
        const std::string arg=argv[i];
        if(arg=="--parallel") parallel=true;
        else if(arg=="--local-time") localTime=true;
        else if(arg=="--csv" && i+1<argc) csv=argv[++i];
        else throw std::invalid_argument("usage: coupling-closed-loop-check [--parallel] [--local-time] [--csv PATH]");
    }
#ifndef _OPENMP
    if(parallel) throw std::invalid_argument("parallel test requires an OpenMP build");
#endif
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 20, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)");
    cfg["solver"]["couplingParallel"]=parallel;
    CoupledNetwork one(cfg);
    Cardio0DBridge zero(closedConfig(),one.ports(),{{1,"Ain"},{2,"Aout"},{3,"Vin"},{4,"Vout"}});
    const double V=one.volume()+zero.volume(); Vector guess(4,0.);
    // Two cycles at 75 bpm. Macrostep > CFL limit exercises subcycling.
    // This is a synthetic numerical benchmark, not a physiological fit.
    // New LTS path exercises a short implicit coupled transient; the
    // existing synchronous two-cycle benchmark is unchanged.
    const double target=localTime?.04:1.6;
    LocalTimeClosedLoopView local(one);
    std::ofstream raw;
    if(!csv.empty()) {
        raw.open(csv);
        if(!raw) throw std::runtime_error("cannot open closed-loop evidence CSV");
        raw<<std::setprecision(17)<<"t0,t1,dt,v1_before,v1_after,v0_before,v0_after,substeps,iterations,rejected";
        for(int k=0;k<4;++k) raw<<",q"<<k<<",p1"<<k<<",p0"<<k<<",dv"<<k<<",work"<<k;
        raw<<'\n';
    }
    double maxMass=0,maxPressure=0,maxWork=0;
    std::size_t steps=0,substeps=0,rejected=0;
    while(one.time()<target && steps<100000) {
        const double t0=one.time(),v1=one.volume(),v0=zero.volume();
        const double dt=std::min(1.2*one.maxDt(),target-t0);
        auto r=localTime?
            advanceClosedLoopAdaptive(local,zero,dt,guess,Vector(4,1e-6),Vector(4,1e4),
                                      RetryPolicy{std::min(1e-13,dt),0.5,18},0.5,1e-8,1e-10):
            advanceClosedLoopAdaptive(one,zero,dt,guess,Vector(4,1e-6),Vector(4,1e4),
                                      RetryPolicy{std::min(1e-13,dt),0.5,18},0.5,1e-8,1e-10);
        const auto& step=r.result;
        guess=step.nonlinear.x;
        ++steps;substeps+=step.distributed.substeps;rejected+=r.rejectedAttempts;
        maxMass=std::max(maxMass,std::abs(one.volume()+zero.volume()-V));
        maxWork=std::max(maxWork,step.pressureWorkResidual);
        if(raw.is_open()) raw<<t0<<','<<one.time()<<','<<r.acceptedDt<<','<<v1<<','<<one.volume()<<','
            <<v0<<','<<zero.volume()<<','<<step.distributed.substeps<<','<<step.nonlinear.iterations<<','<<r.rejectedAttempts;
        for(std::size_t k=0;k<4;++k) {
            const auto& port=step.distributed.ports[k];
            const double p0=pressureToSI(zero.state().p.at(8+k));
            maxPressure=std::max(maxPressure,std::abs(port.meanPressure-p0));
            if(raw.is_open()) raw<<','<<guess[k]<<','<<port.meanPressure<<','<<p0<<','<<port.outwardVolume<<','<<port.outwardPressureWork;
        }
        if(raw.is_open()) raw<<'\n';
        if(maxMass>1e-12 || maxPressure>1e-4 || maxWork>1e-9 || one.time()!=zero.time())
            throw std::runtime_error("closed-loop mass, pressure, work or time mismatch");
    }
    if(one.time()!=target || steps<(localTime?2u:100u) || substeps<=steps)
        throw std::runtime_error("two-cycle subcycling benchmark incomplete");
    if(raw.is_open()) {raw.close();if(!raw) throw std::runtime_error("failed writing evidence CSV");}
    std::cout<<std::setprecision(12)<<(localTime?"synthetic implicit 0D-1D LTS transient passed: t=":"synthetic 0D-1D two-cycle checks passed: t=")<<one.time()
             <<" steps="<<steps<<" substeps="<<substeps<<" rejected="<<rejected
             <<" initial_volume_m3="<<V<<" max_drift_m3="<<maxMass
             <<" max_pressure_residual_Pa="<<maxPressure<<" max_work_residual_J="<<maxWork<<'\n';
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
