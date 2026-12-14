#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <array>
#include <iostream>
#include <iomanip>
using namespace eon::cardio1d;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
YAML::Node config(double p1,double p2,bool parallel=false){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
venousValves:
  - {node: 2, resistance: 2e8, crackingPressure: 0.25}
network:
  - {label: vein1, sn: 1, tn: 2, L: 0.05, M: 10, R0: 0.003, E: 700000, h0: 0.0003, Pd: 0, vesselType: vein, Pext: 66.661, Pinit: 60, inlet: external}
  - {label: vein2, sn: 2, tn: 3, L: 0.05, M: 10, R0: 0.003, E: 700000, h0: 0.0003, Pd: 0, vesselType: vein, Pext: 66.661, Pinit: 60, outletType: external}
)");
    cfg["network"][0]["Pinit"]=p1;cfg["network"][1]["Pinit"]=p2;
    cfg["solver"]["couplingParallel"]=parallel;return cfg;
}
std::array<PortCommand,2> pressures(double p1,double p2){return {{{1,Control::pressure,p1},{3,Control::pressure,p2}}};}
void compare(const CoupledNetwork& a,const CoupledNetwork& b){
    check(a.time()==b.time()&&a.volume()==b.volume()&&a.maxDt()==b.maxDt(),"snapshot time or inventory mismatch");
    const auto x=a.committedFields(),y=b.committedFields();check(x.size()==y.size(),"snapshot topology");
    for(std::size_t i=0;i<x.size();++i)check(x[i].area==y[i].area&&x[i].flow==y[i].flow&&x[i].previousArea==y[i].previousArea,"snapshot field mismatch");
}
void run(double p1,double p2,bool open){
    auto cfg=config(p1,p2);
    CoupledNetwork n(cfg);
    // External configuration mutation must not leak into a committed clone.
    cfg["venousValves"][0]["resistance"]=1.;
    const double t=0, V=n.volume(),h=0.2*n.maxDt();
    auto r=n.trialStep(h,pressures(p1,p2));
    check(r.valves.size()==1&&r.valves[0].node==2,"valve topology");
    auto v=r.valves[0];check(v.last.open==open,"valve state");
    check(v.last.flow>=0&&v.last.lossPower>=0&&v.last.upstream.outflow+v.last.downstream.outflow==0,"valve physical flux");
    check(v.last.upstream.area<3.141592653589793*9e-6&&v.last.downstream.area<3.141592653589793*9e-6,"test did not exercise collapsed vessels");
    if(open) {
        check(std::abs(v.last.headDrop-0.25-2e8*v.last.flow)<1e-7,"valve total pressure law");
        check(v.forwardVolume>0&&v.openDuration==h&&v.dissipatedHeadWork>0,"open valve integration");
    } else check(v.last.headDrop<=0.25&&v.forwardVolume==0&&v.openDuration==0&&v.dissipatedHeadWork==0,"closed valve leakage");
    check(std::abs(r.volumeResidual)<1e-17,"native mass balance");
    bool rejected=false;try{auto c=n.cloneCommitted();}catch(const std::logic_error&){rejected=true;}check(rejected,"pending clone accepted");
    n.rollback();check(n.time()==t&&n.volume()==V,"valve trial rollback");
    auto repeat=n.trialStep(h,pressures(p1,p2));check(repeat.valves[0].forwardVolume==v.forwardVolume,"valve replay");n.commit();
    auto clone=n.cloneCommitted();compare(n,*clone);
    const auto payload=n.checkpointCommitted();
    CoupledNetwork restart(config(p1,p2));restart.restoreCommitted(payload);
    check(restart.checkpointCommitted()==payload,"checkpoint exact round trip");compare(n,restart);
    for(const auto& bad:{payload.substr(0,payload.size()/2),payload+" junk"}) {
        bool failed=false;try{restart.restoreCommitted(bad);}catch(const std::invalid_argument&){failed=true;}
        check(failed&&restart.checkpointCommitted()==payload,"corrupt checkpoint changed state");
    }
    CoupledNetwork wrong(config(p1+1.,p2));bool wrongRejected=false;
    try{wrong.restoreCommitted(payload);}catch(const std::invalid_argument&){wrongRejected=true;}
    check(wrongRejected&&wrong.time()==0.,"changed configuration restored");

    const double dt=0.3*n.maxDt();
    auto a=n.trialWindow(dt,pressures(p1,p2)),b=clone->trialWindow(dt,pressures(p1,p2));
    check(a.volumeAfter==b.volumeAfter&&a.valves[0].forwardVolume==b.valves[0].forwardVolume,"native clone replay");
    auto c=restart.trialWindow(dt,pressures(p1,p2));
    check(c.volumeAfter==a.volumeAfter&&c.valves[0].forwardVolume==a.valves[0].forwardVolume,"restart replay");
    n.commit();clone->commit();restart.commit();compare(n,*clone);compare(n,restart);
    check(n.checkpointCommitted()==restart.checkpointCommitted(),"restart exact continued state");
    const auto nTime=n.time(),nVolume=n.volume();clone->trialStep(0.2*clone->maxDt(),pressures(p1,p2));clone->commit();
    check(n.time()==nTime&&n.volume()==nVolume&&clone->time()>nTime,"clone isolation");
    std::cout<<(open?"open":"closed")<<" collapsed-vein valve Q="<<v.last.flow<<" m3/s head="<<v.last.headDrop<<" Pa\n";
}
void switching(){
    CoupledNetwork n(config(60.,60.)), parallel(config(60.,60.,true));
    const double initial=n.volume();double transfer=0.,work=0.;int opened=0,closed=0;double maxResidual=0.;
    // Drive two complete sinusoidal pressure reversals while staying collapsed.
    const double end=0.4;
    for(int step=0;n.time()<end&&step<100000;++step){
        const double h=std::min(0.2*n.maxDt(),end-n.time());
        if(n.time()+h<=n.time())throw std::runtime_error("unrepresentable time");
        const double delta=2.0*std::sin(2.*3.141592653589793*(n.time()+0.5*h)/0.2);
        const auto cmd=pressures(60.+delta,60.-delta);
        const auto a=n.trialStep(h,cmd),b=parallel.trialStep(h,cmd);
        check(a.volumeAfter==b.volumeAfter&&a.valves[0].forwardVolume==b.valves[0].forwardVolume,"serial/parallel valve mismatch");
        const auto& v=a.valves[0];
        check(v.last.flow>=0&&v.dissipatedHeadWork>=0,"negative valve flow or loss");
        if(v.last.open){++opened;check(std::abs(v.last.headDrop-0.25-2e8*v.last.flow)<1e-7,"switch open head law");}
        else{++closed;check(v.forwardVolume==0.&&v.last.headDrop<=0.25,"switch closed law");}
        transfer+=a.outwardVolume;work+=v.dissipatedHeadWork;
        maxResidual=std::max(maxResidual,std::abs(a.volumeResidual));
        check(std::abs(a.volumeResidual)<1e-17,"switching mass balance");
        n.commit();parallel.commit();
    }
    compare(n,parallel);check(n.time()==end&&opened>0&&closed>0&&work>0,"switching incomplete");
    check(std::abs(n.volume()-initial+transfer)<1e-16,"switching cumulative volume");
    std::cout<<std::setprecision(15)<<"switching t="<<n.time()<<" open="<<opened<<" closed="<<closed
        <<" max_mass_m3="<<maxResidual<<" cumulative_mass_m3="<<std::abs(n.volume()-initial+transfer)<<" loss_J="<<work<<'\n';
}
void localValve(double p1,double p2,bool open){
    CoupledNetwork n(config(p1,p2));
    const auto initial=n.checkpointCommitted();
    const double h=.2*n.maxDt();
    const auto ref=n.trialStep(h,pressures(p1,p2));n.rollback();
    const auto lts=n.trialLocalWindow(h,pressures(p1,p2),.5);
    check(lts.step.substeps==1&&lts.step.valves.size()==1,"local valve receipt");
    const auto& v=lts.step.valves[0];
    check(v.last.open==open&&v.forwardVolume==ref.valves[0].forwardVolume&&
          v.dissipatedHeadWork==ref.valves[0].dissipatedHeadWork,"local valve single tick equivalence");
    check(std::abs(lts.step.volumeResidual)<1e-17,"local valve mass");
    n.rollback();check(n.checkpointCommitted()==initial,"local valve rollback");
    const auto multi=n.trialLocalWindow(1.2*n.maxDt(),pressures(p1,p2),.5);
    check(multi.step.substeps>1&&multi.step.valves[0].forwardVolume>=0&&
          multi.step.valves[0].dissipatedHeadWork>=0&&
          std::abs(multi.step.volumeResidual)<1e-16,"local valve shared microticks");
    n.commit();
}
int main()try{
    run(62.,58.,true);run(58.,62.,false);switching();
    localValve(62.,58.,true);localValve(58.,62.,false);
    auto c=config(60.,60.);c["venousValves"][0]["node"]=1;
    bool failed=false;try{CoupledNetwork n(c);}catch(const std::invalid_argument&){failed=true;}
    check(failed,"terminal valve accepted");
    c=config(60.,60.);c["network"][0]["R_distal"]=1e8;failed=false;
    try{CoupledNetwork n(c);}catch(const std::invalid_argument&){failed=true;}check(failed,"double counting junction resistance accepted");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
