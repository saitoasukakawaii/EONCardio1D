#include <eoncardio1d/LoadedNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
YAML::Node config(bool vein,bool cache,bool parallel){
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network:
  - {label: fast, sn: 1, tn: 2, L: 0.05, M: 64, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, reconstruction: mc}
  - {label: stem, sn: 2, tn: 3, L: 0.1, M: 8, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, reconstruction: mc, R_distal: 2e7}
  - {label: left, sn: 3, tn: 4, L: 0.1, M: 8, R0: 0.0022, E: 700000, h0: 0.00022, Pd: 10000, outletType: external, reconstruction: mc}
  - {label: right, sn: 3, tn: 5, L: 0.1, M: 8, R0: 0.0022, E: 700000, h0: 0.00022, Pd: 10000, outletType: external, reconstruction: mc}
)");
    c["solver"]["couplingReuseLocalJunctions"]=cache;
    c["solver"]["couplingParallel"]=parallel;
    if(vein)for(auto v:c["network"]){v["vesselType"]="vein";v["Pd"]=0.;v["Pext"]=66.661;v["Pinit"]=60.;}
    return c;
}
void equal(const CoupledNetwork& a,const CoupledNetwork& b){
    require(a.time()==b.time()&&a.volume()==b.volume()&&a.maxDt()==b.maxDt(),"cache committed inventory/clock/CFL");
    const auto x=a.committedFields(),y=b.committedFields();require(x.size()==y.size(),"cache topology");
    for(std::size_t k=0;k<x.size();++k)require(x[k].area==y[k].area&&x[k].flow==y[k].flow&&x[k].staticPressurePa==y[k].staticPressurePa&&x[k].positionM==y[k].positionM,"cache field mismatch");
}
void compare(const LocalStepResult& a,const LocalStepResult& b){
    require(a.step.outwardVolume==b.step.outwardVolume&&a.step.volumeResidual==b.step.volumeResidual&&a.step.ports.size()==b.step.ports.size(),"cache volume mismatch");
    require(a.vesselUpdates==b.vesselUpdates&&a.maxLocalVolumeResidual==b.maxLocalVolumeResidual&&a.cellUpdates==b.cellUpdates,"cache schedule mismatch");
    require(a.junctionReuses==0&&a.junctionSolves==b.junctionSolves+b.junctionReuses,"cache counter mismatch");
    for(std::size_t k=0;k<a.step.ports.size();++k){
        const auto& x=a.step.ports[k];const auto& y=b.step.ports[k];
        require(x.outwardVolume==y.outwardVolume&&x.outwardPressureWork==y.outwardPressureWork&&x.outwardMoment==y.outwardMoment&&x.meanPressure==y.meanPressure,"cache port exchange mismatch");
    }
    require(a.loads.size()==b.loads.size(),"cache load count");
    for(std::size_t k=0;k<a.loads.size();++k){
        const auto& x=a.loads[k];const auto& y=b.loads[k];
        require(x.final.pc==y.final.pc&&x.final.q==y.final.q&&x.storageChange==y.storageChange&&x.distalVolume==y.distalVolume,"cache changed dynamic load");
    }
}
void run(bool vein,bool parallel,const char* reconstruction="mc"){
    auto base=config(vein,false,false),reuse=config(vein,true,parallel);
    for(auto v:base["network"])v["reconstruction"]=reconstruction;
    for(auto v:reuse["network"])v["reconstruction"]=reconstruction;
    CoupledNetwork ref(base),cached(reuse);
    const double p=vein?60.:10000.;
    std::vector<Outlet> loads{{{2e8,1e9,1e-9,p},p,0.},{{0.,1e9,0.,p},p,0.}};
    auto other=loads;std::size_t solves=0,hits=0;
    // First window has a strict disparity in the vessel CFL levels. Test
    // failure/rollback and replay from the exact same accepted state.
    const auto initial=cached.checkpointCommitted();const double macro=2*cached.maxDt();
    auto r=cached.trialLocalLoadedWindow(macro,vein?1e-9:1e-7,other,.5);
    require(r.junctionReuses>0,"fixture did not exercise reuse");
    cached.rollback();require(cached.checkpointCommitted()==initial,"cache rollback changed state");
    bool rejected=false;try{cached.trialLocalLoadedWindow(macro,1e6,other,.5);}catch(const std::runtime_error&){rejected=true;}
    require(rejected&&!cached.hasTrial()&&cached.checkpointCommitted()==initial,"cache failure rollback");
    const auto replay=cached.trialLocalLoadedWindow(macro,vein?1e-9:1e-7,other,.5);
    require(replay.junctionReuses==r.junctionReuses&&replay.step.outwardVolume==r.step.outwardVolume,"cache replay changed");cached.rollback();
    for(int k=0;k<160;++k){
        // Excite both positive and reverse flow. Vary the common macro interval.
        const double q=(vein?1e-9:1e-7)*std::sin(.13*(k+1));
        const double h=(k%3==0?.25:2.)*ref.maxDt();
        const auto a=advanceLoadedNetworkLocal(ref,loads,h,q,.5),b=advanceLoadedNetworkLocal(cached,other,h,q,.5);
        compare(a,b);equal(ref,cached);
        if(k%3==0)require(b.junctionReuses==0,"cache leaked into next single-tick window");
        solves+=b.junctionSolves;hits+=b.junctionReuses;
    }
    require(hits>0&&solves>0,"no genuine repeated node evaluations");
    std::cout<<(vein?"vein":"artery")<<" cache exact: parallel="<<parallel<<" solves="<<solves<<" reuses="<<hits<<" time_s="<<std::setprecision(17)<<cached.time()<<'\n';
}
}
int main()try{
    run(false,false);run(true,false);run(false,false,"characteristic_csl");
#ifdef _OPENMP
    run(false,true);run(true,true);run(false,true,"characteristic_csl");
#endif
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
