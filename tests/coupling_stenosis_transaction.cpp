// JUNCTION-06c: real-library opt-in stateful stenosis transactions.
#include "eoncardio1d/CoupledNetwork.hpp"
#include <algorithm>
#include <yaml-cpp/yaml.h>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
using namespace eon::cardio1d;
namespace {
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void rejected(F&& f,const char* why){
    bool failed=false;try{f();}catch(const std::exception&){failed=true;}
    check(failed,why);
}
YAML::Node config(int direction,bool parallel){
    auto c=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 0.2, Ccfl: 0.2, couplingStenosis: true, couplingConservativeJunctions: true}
network:
  - {label: up, sn: 1, tn: 2, L: 0.03, M: 12, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., stenosis: true, stenosis rate: 0.5, Ls: 0.006, inlet: external}
  - {label: middle, sn: 2, tn: 3, L: 0.03, M: 16, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., stenosis: true, stenosis rate: 0.8, Ls: 0.006}
  - {label: down, sn: 3, tn: 4, L: 0.03, M: 20, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., outletType: external}
)");
    c["solver"]["couplingParallel"]=parallel;
    for(int k=0;k<3;++k)c["network"][k]["Pext"]=150.*(direction>0?2-k:k);
    return c;
}
std::array<PortCommand,2> commands(int direction){
    return {{{1,Control::pressure,direction>0?300.:0.},{4,Control::pressure,direction>0?0.:300.}}};
}
using History=std::array<double,2>;
constexpr double transientK3=1.2*1060.*.006/(std::numbers::pi*.003*.003);
History audit(const StepResult& s,const History& before,bool single,bool mixed){
    check(s.stenoses.size()==2&&s.substeps>=1,"missing stenosis receipt");
    check(std::abs(s.volumeResidual)<1e-15,"transaction volume balance");
    History after{};
    for(std::size_t k=0;k<2;++k){
        const auto& a=s.stenoses[k];const auto& v=a.last;
        check(a.node==k+2&&v.upstream.outflow==v.flow&&v.downstream.outflow==-v.flow,
              "node identity or exact mass");
        if(single)check(s.substeps==1&&v.previousFlow==before[k],"wrong previous accepted flow");
        check(v.dissipatedWork>=0.&&v.backwardEulerDefect>=0.&&a.dissipatedWork>=0.&&a.backwardEulerDefect>=0.,
              "negative physical or numerical dissipation");
        // A single network can combine a purely resistive lesion and a
        // transient lesion. Independently reconstruct both work balances.
        const double k3=mixed&&k==0?0.:transientK3;
        const double severity=k==0?.5:.8,a0=std::numbers::pi*.003*.003,as=(1.-severity)*a0;
        const double ds=2.*std::sqrt(as/std::numbers::pi);
        const double k1=32.*(.83*.006+1.64*ds)/as*.004*std::numbers::pi/(4.*as);
        const double k2=std::pow(a0/as-1.,2)*1.52*1060./(2.*a0*a0);
        const double q=v.flow,localResistive=k1*q+k2*q*std::abs(q);
        const double localInertial=k3*(q-v.previousFlow)/v.dt;
        const double localHead=v.upstream.pressure-v.downstream.pressure+
            .5*1060.*(std::pow(q/v.upstream.area,2)-std::pow(q/v.downstream.area,2));
        const double localScale=std::max({std::abs(localHead),std::abs(localResistive),std::abs(localInertial)});
        check(std::abs(v.residual)<2e-6+2e-10*localScale,"pressure drop residual");
        check(std::abs(v.headDrop-localHead)<2e-6+2e-10*std::abs(localHead),"reported head mismatch");
        check(std::abs(v.resistiveDrop-localResistive)<1e-10+1e-10*std::abs(localResistive),"reported resistance mismatch");
        check(std::abs(v.inertialDrop-localInertial)<1e-10+1e-10*std::abs(localInertial),"reported inertia mismatch");
        check(std::abs(v.residual-(localHead-localResistive-localInertial))<1e-7+1e-10*localScale,"reported residual mismatch");
        const double tangent=-(1060.*(v.upstream.waveSpeed/v.upstream.area+
            v.downstream.waveSpeed/v.downstream.area)+k1+2.*k2*std::abs(q)+k3/v.dt);
        check(std::abs(v.residualDerivative-tangent)<1e-8+1e-10*std::abs(tangent),"reported tangent mismatch");
        check(std::abs(v.dissipatedWork-v.dt*q*localResistive)<1e-18+1e-10*std::abs(v.dissipatedWork),
              "reported dissipated work mismatch");
        check(std::abs(v.storageChange-.5*k3*(q*q-v.previousFlow*v.previousFlow))<1e-18+1e-10*std::abs(v.storageChange),
              "reported local storage mismatch");
        check(std::abs(v.backwardEulerDefect-.5*k3*(q-v.previousFlow)*(q-v.previousFlow))<1e-18+1e-10*std::abs(v.backwardEulerDefect),
              "reported local BE defect mismatch");
        const double exactStorage=.5*k3*(v.flow*v.flow-before[k]*before[k]);
        check(std::abs(a.storageChange-exactStorage)<1e-20+1e-10*std::abs(exactStorage),
              "inertial energy does not telescope");
        check(std::abs(a.headWork-a.dissipatedWork-a.storageChange-a.backwardEulerDefect)<1e-17,
              "window work balance");
        after[k]=v.flow;
    }
    return after;
}
void same(const StepResult& a,const StepResult& b){
    check(a.substeps==b.substeps&&a.volumeAfter==b.volumeAfter&&a.outwardVolume==b.outwardVolume,
          "transaction replay inventory");
    for(std::size_t k=0;k<a.ports.size();++k)
        check(a.ports[k].meanPressure==b.ports[k].meanPressure&&
              a.ports[k].outwardVolume==b.ports[k].outwardVolume,"transaction replay port");
    check(a.stenoses.size()==b.stenoses.size(),"replay stenosis count");
    for(std::size_t k=0;k<a.stenoses.size();++k){
        const auto& x=a.stenoses[k];const auto& y=b.stenoses[k];
        check(x.last.flow==y.last.flow&&x.last.previousFlow==y.last.previousFlow&&x.last.dt==y.last.dt&&
              x.last.upstream.area==y.last.upstream.area&&x.last.downstream.area==y.last.downstream.area&&
              x.signedVolume==y.signedVolume&&x.dissipatedWork==y.dissipatedWork&&
              x.storageChange==y.storageChange&&x.backwardEulerDefect==y.backwardEulerDefect&&x.headWork==y.headWork,
              "transaction replay stenosis history/work");
    }
}
void run(int direction,bool parallel,bool mixed){
    auto cfg=config(direction,parallel);
    if(mixed)cfg["network"][0]["stenosis_inertia"]=false;
    CoupledNetwork n(cfg);
    check(!n.supportsLocalTime(),"stateful LTS advertised");
    const auto initial=n.checkpointCommitted();
    check(initial.rfind("EON1D 2 ",0)==0&&initial.find("STENOSIS 2 ")!=std::string::npos,"missing v2 history");
    const auto cmd=commands(direction);const double h=.2*n.maxDt();
    const auto first=n.trialStep(h,cmd);auto history=audit(first,{},true,mixed);
    check(history[0]*direction>0.&&history[1]*direction>0.,"signed initial flow");
    rejected([&]{n.cloneCommitted();},"pending clone accepted");
    n.rollback();check(n.checkpointCommitted()==initial,"first trial history rollback");
    const auto retry=n.trialStep(h,cmd);same(first,retry);n.commit();
    const auto committed=n.checkpointCommitted();
    check(committed!=initial&&n.time()==h,"stateful commit missing");
    const double dt=2.1*n.maxDt();
    const auto window=n.trialWindow(dt,cmd,.3);
    const auto after=audit(window,history,false,mixed);
    check(window.substeps>1,"not a multi-step window");
    // Force a failure AFTER one successful micro-step, which has already
    // advanced the two histories. The next trial must start from the same state.
    rejected([&]{n.trialWindow(dt,cmd,.3,1);},"partial trial unexpectedly accepted");
    check(!n.hasTrial()&&n.checkpointCommitted()==committed,"partial failure leaked history");
    const auto repeat=n.trialWindow(dt,cmd,.3);same(window,repeat);
    n.rollback();check(n.checkpointCommitted()==committed,"explicit rollback leaked history");
    auto bad=cmd;bad[1].value=-1e9;
    rejected([&]{n.trialStep(.1*n.maxDt(),bad);},"invalid external pressure accepted");
    check(!n.hasTrial()&&n.checkpointCommitted()==committed,"late boundary failure leaked history");
    rejected([&]{n.trialLocalWindow(h,cmd,.5);},"stateful LTS accepted");
    check(n.checkpointCommitted()==committed,"LTS rejection changed state");
    auto clone=n.cloneCommitted();CoupledNetwork restart(cfg);restart.restoreCommitted(committed);
    check(clone->checkpointCommitted()==committed&&restart.checkpointCommitted()==committed,"v2 restore or clone");
    const auto pos=committed.rfind("STENOSIS ");
    check(pos!=std::string::npos,"checkpoint history section missing");
    for(const auto& payload:{committed.substr(0,pos)+"STENOSIS 2 2 0 3 0 ",
                             committed.substr(0,pos)+"STENOSIS 2 3 0 2 0 ",
                             committed+"junk"}){
        rejected([&]{restart.restoreCommitted(payload);},"bad history accepted");
        check(restart.checkpointCommitted()==committed,"bad history changed committed state");
    }
    auto a=n.trialWindow(dt,cmd,.3),b=clone->trialWindow(dt,cmd,.3),c=restart.trialWindow(dt,cmd,.3);
    same(window,a);same(a,b);same(a,c);n.commit();clone->commit();restart.commit();
    check(n.checkpointCommitted()==clone->checkpointCommitted()&&n.checkpointCommitted()==restart.checkpointCommitted(),
          "continued checkpoint mismatch");
    const double wfDt=.6*n.maxDt();
    PressureWaveform wf{{cmd[0].value,cmd[1].value},{10.,-10.}};
    auto wa=n.trialPressureWaveform(wfDt,wf,4,.5),wb=restart.trialPressureWaveform(wfDt,wf,4,.5);
    audit(wa,after,false,mixed);same(wa,wb);n.commit();restart.commit();
    check(n.checkpointCommitted()==restart.checkpointCommitted(),"waveform restart equivalence");
    std::cout<<"stenosis transactions: direction="<<direction<<" parallel="<<parallel<<" mixed="<<mixed<<" substeps="<<window.substeps<<" PASS\n";
}
}
int main(int argc,char** argv)try{
    check(argc==2,"usage: coupling-stenosis-transaction-check serial|parallel");
    std::string lane=argv[1];check(lane=="serial"||lane=="parallel","invalid lane");
    for(bool mixed:{false,true})for(int sign:{1,-1})run(sign,lane=="parallel",mixed);
    auto cfg=config(1,false);cfg["solver"]["couplingStenosis"]=false;
    rejected([&]{CoupledNetwork n(cfg);},"implicit activation accepted");
    cfg=config(1,false);cfg["network"][1]["R_proximal"]=0.;
    rejected([&]{CoupledNetwork n(cfg);},"overlapping resistance accepted");
    cfg=config(1,false);cfg["network"][1]["vesselType"]="vein";
    rejected([&]{CoupledNetwork n(cfg);},"venous stenosis accepted");
    cfg=config(1,false);cfg["solver"]["couplingElasticViscoPorts"]=true;cfg["network"][1]["viscoelastic"]=true;
    rejected([&]{CoupledNetwork n(cfg);},"viscoelastic stenosis accepted");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
