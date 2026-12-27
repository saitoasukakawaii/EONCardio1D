#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/LoadedNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include "eoncardio1d/LocalTimeError.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace eon::cardio1d;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
YAML::Node config(bool vein=false) {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.1, M: 64, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, reconstruction: mc}
  - {label: left, sn: 2, tn: 3, L: 0.1, M: 8, R0: 0.0022, E: 700000, h0: 0.00022, Pd: 10000, outletType: external, reconstruction: mc}
  - {label: right, sn: 2, tn: 4, L: 0.1, M: 8, R0: 0.0022, E: 700000, h0: 0.00022, Pd: 10000, outletType: external, reconstruction: mc}
)");
    if(vein) {
        auto network=cfg["network"];
        for(std::size_t i=0;i<network.size();++i) {
            auto v=network[i];
            v["vesselType"]="vein";v["Pd"]=0.;v["Pext"]=66.661;v["Pinit"]=60.;
        }
    }
    return cfg;
}
std::vector<PortCommand> commands(const CoupledNetwork& net,double p,double d) {
    std::vector<PortCommand> c;for(auto& port:net.ports())c.push_back({port.node,Control::pressure,p+(port.end==End::inlet?d:0.)});return c;
}
long double inventory(const CoupledNetwork& net){
    long double v=0;for(const auto& f:net.committedFields())for(double a:f.area)v+=static_cast<long double>(a)*.1L/f.area.size();return v;
}
struct Receipt{std::size_t windows=0,ticks=0,work=0,referenceWork=0;double mass=0,peakFlow=0,localMass=0;};
Receipt run(CoupledNetwork& net,double macro,double end,double p,double d,bool local) {
    const long double initial=inventory(net);long double outward=0;Receipt r;
    while(net.time()<end){
        const double dt=std::min(macro,end-net.time());
        // Midpoint-sampled sinusoidal pressure, held over each macro interval.
        // Changing the macro grid also changes the forcing quadrature.
        const auto c=commands(net,p,d*std::sin(40*(net.time()+.5*dt)));
        StepResult s{};
        if(local){auto t=net.trialLocalWindow(dt,c,.5);s=std::move(t.step);r.work+=t.cellUpdates;r.referenceWork+=t.synchronousCellUpdates;r.localMass=std::max(r.localMass,t.maxLocalVolumeResidual);}
        else{s=net.trialWindow(dt,c,.125);r.work+=80*s.substeps;r.referenceWork+=80*s.substeps;}
        for(auto& port:s.ports)outward+=port.outwardVolume;
        r.ticks+=s.substeps;++r.windows;net.commit();
        r.mass=std::max(r.mass,double(std::abs(inventory(net)-initial+outward)));
        require(r.mass<1e-15,"independent long-window mass balance");
        const auto f=net.committedFields();require(f[1].area==f[2].area&&f[1].flow==f[2].flow,"symmetric daughters");
        for(auto& v:f)for(double q:v.flow)r.peakFlow=std::max(r.peakFlow,std::abs(q));
    }
    return r;
}
double error(const CoupledNetwork& a,const CoupledNetwork& b){
    long double sum=0,scale=0;const auto x=a.committedFields(),y=b.committedFields();
    for(std::size_t k=0;k<x.size();++k)for(std::size_t j=0;j<x[k].flow.size();++j){
        const long double d=x[k].flow[j]-y[k].flow[j];sum+=d*d;scale+=static_cast<long double>(y[k].flow[j])*y[k].flow[j];}
    return std::sqrt(double(sum/scale));
}
void native(bool vein, const char* reconstruction="mc"){
    auto cfg=config(vein);
    for(auto v:cfg["network"])v["reconstruction"]=reconstruction;
    CoupledNetwork net(cfg);const double p=vein?60.:10000.,d=vein?.03:30.;
    const double macro=2.*net.maxDt();const auto c=commands(net,p,d);
    const auto cfl=net.committedCfl();require(cfl.size()==3&&cfl[0].label=="parent"&&cfl[0].cells==64,"native per-vessel CFL");
    const auto initial=net.checkpointCommitted();
    auto t=net.trialLocalWindow(macro,c,.5);
    require(t.vesselUpdates[0]>t.vesselUpdates[1]&&t.vesselUpdates[1]==t.vesselUpdates[2],"real local steps");
    require(t.cellUpdates<t.synchronousCellUpdates,"reduced FV updates");
    net.rollback();require(net.checkpointCommitted()==initial,"whole-window rollback");
    auto first=net.trialLocalWindow(macro,c,.5);net.commit();const auto saved=net.checkpointCommitted();
    net.restoreCommitted(initial);auto second=net.trialLocalWindow(macro,c,.5);net.commit();
    require(first.step.outwardVolume==second.step.outwardVolume&&net.checkpointCommitted()==saved,"exact repeatability");
    // Invalid physical command fails after reconstruction; entire accepted state unchanged.
    auto bad=c;bad.front().value=-1e12;
    bool rejected=false;try{net.trialLocalWindow(macro,bad,.5);}catch(const std::runtime_error&){rejected=true;}
    require(rejected&&!net.hasTrial()&&net.checkpointCommitted()==saved,"failure rollback");
    // Level-zero should reproduce the synchronous one-step discretization.
    auto a=net.cloneCommitted(),b=net.cloneCommitted();const double small=.25*net.maxDt();
    a->trialLocalWindow(small,c,.5);a->commit();b->trialStep(small,c);b->commit();
    require(error(*a,*b)<1e-10,"level-zero equivalence");
    CoupledNetwork local(cfg),fine(cfg),ref(cfg);
    const double end=vein?.15:.04;
    auto l=run(local,macro,end,p,d,true);auto f=run(fine,macro*.5,end,p,d,true);auto r=run(ref,macro*.25,end,p,d,false);
    const double e=error(local,ref),ef=error(fine,ref);
    require(l.peakFlow>0&&e<.15&&ef<e,"native time refinement");
#ifdef _OPENMP
    auto parallelCfg=YAML::Clone(cfg);parallelCfg["solver"]["couplingParallel"]=true;
    CoupledNetwork parallel(parallelCfg);
    const auto pr=run(parallel,macro,end,p,d,true);
    const auto sx=local.committedFields(),px=parallel.committedFields();
    require(pr.work==l.work&&pr.mass==l.mass&&pr.localMass==l.localMass,"parallel LTS work/ledger reproducibility");
    for(std::size_t k=0;k<sx.size();++k)require(sx[k].area==px[k].area&&sx[k].flow==px[k].flow,"parallel LTS field reproducibility");
#endif
    std::cout<<std::setprecision(17)<<(vein?"vein":"artery")<<" LTS: macro="<<macro<<" windows="<<l.windows<<" ticks="<<l.ticks<<" FV_updates="<<l.work<<" all_fast_updates="<<l.referenceWork<<" max_mass="<<l.mass<<" flow_error="<<e<<" refined_flow_error="<<ef<<" max_local_mass="<<l.localMass<<" ref_mass="<<r.mass<<"\n";
}
void loaded(const char* reconstruction="mc"){
    auto cfg=config();
    for(auto v:cfg["network"])v["reconstruction"]=reconstruction;
    CoupledNetwork net(cfg),reference(cfg);
    std::vector<Outlet> loads{{{2e8,1e9,1e-9,10000.},10000.,0.},{{0.,1e9,0.,10000.},10000.,0.}};
    auto refLoads=loads;const auto initial=net.checkpointCommitted();
    const double macro=2*net.maxDt(),small=.25*net.maxDt();
    auto a=net.trialLocalLoadedWindow(small,1e-7,loads,.5);net.commit();
    auto b=advanceLoadedNetworkDirect(reference,refLoads,small,1e-7);
    require(a.loads[0].final.pc==refLoads[0].pc&&a.loads[1].final.pc==refLoads[1].pc,"single tick load equivalence");
    require(error(net,reference)<1e-10,"single tick loaded FV equivalence");
    net.restoreCommitted(initial);reference.restoreCommitted(initial);refLoads=loads;
    const auto pending=net.trialLocalLoadedWindow(macro,1e-7,loads,.5);
    require(loads[0].pc==10000.&&loads[0].q==0.,"load trial input untouched");net.rollback();
    require(net.checkpointCommitted()==initial,"loaded trial rollback");
    bool rejected=false;try{advanceLoadedNetworkLocal(net,loads,macro,1e6);}catch(const std::runtime_error&){rejected=true;}
    require(rejected&&!net.hasTrial()&&net.checkpointCommitted()==initial&&loads[0].pc==10000.&&loads[0].q==0.,"failed load window rollback");
    const auto total=[&]{long double v=inventory(net);for(auto& l:loads)v+=static_cast<long double>(l.law.compliance)*l.pc;return v;};
    const long double v0=total();long double input=0,distal=0;double mass=0,pressure=0;
    std::size_t work=0,fast=0;
    for(int k=0;k<200;++k){
        const double q=1e-7*(1.+.5*std::sin(.03*k));
        const auto r=advanceLoadedNetworkLocal(net,loads,macro,q,.5);
        work+=r.cellUpdates;fast+=r.synchronousCellUpdates;
        for(std::size_t j=0;j<net.ports().size();++j)if(net.ports()[j].end==End::inlet)input-=r.step.ports[j].outwardVolume;
        for(const auto& l:r.loads){distal+=l.distalVolume;pressure=std::max(pressure,l.maxPressureResidual);}
        mass=std::max(mass,double(std::abs(total()-v0-input+distal)));
        const double target=net.time();while(reference.time()<target){
            const double h=std::min(.25*reference.maxDt(),target-reference.time());
            advanceLoadedNetworkDirect(reference,refLoads,h,q);
        }
    }
    const double err=error(net,reference);
    require(mass<1e-15&&pressure<1e-5&&err<.02&&work<fast,"dynamic load multirate qualification");
    std::cout<<std::setprecision(17)<<"loaded LTS: windows=200 mass="<<mass<<" pressure_residual="<<pressure<<" flow_error="<<err<<" FV_updates="<<work<<" all_fast_updates="<<fast<<'\n';
}
void waveformAndError(){
    CoupledNetwork n(config());
    const auto before=n.checkpointCommitted();
    const double h=.25*n.maxDt();
    const auto c=commands(n,10000.,30.);
    PressureWaveform p;
    for(const auto& port:n.ports()){
        const auto it=std::find_if(c.begin(),c.end(),[&](const auto& x){return x.node==port.node;});
        require(it!=c.end()&&it->control==Control::pressure,"pressure test controls");
        p.center.push_back(it->value);p.amplitude.push_back(0.);
    }
    const auto held=n.trialLocalWindow(h,c,.5);
    n.rollback();
    const auto wave=n.trialLocalPressureWaveform(h,p,.5);
    require(held.step.volumeAfter==wave.step.volumeAfter&&
            held.step.outwardVolume==wave.step.outwardVolume,"constant waveform compatibility");
    n.rollback();
    p.amplitude[0]=1.;
    const auto varying=n.trialLocalPressureWaveform(1.5*n.maxDt(),p,.5);
    require(varying.step.substeps>1&&std::abs(varying.step.volumeResidual)<1e-16,
            "affine pressure LTS inventory");
    n.rollback();
    const auto estimate=estimateLocalError(n,h,c);
    require(std::isfinite(estimate.scaledDifference)&&estimate.suggestedDt>0&&
            n.checkpointCommitted()==before,"step doubling is read-only");
    bool failed=false;
    try{estimateLocalError(n,h,c,LocalErrorControl{0.});}catch(const std::invalid_argument&){failed=true;}
    require(failed&&n.checkpointCommitted()==before,"invalid estimator controls");
}
void adaptiveAcceptance(){
    CoupledNetwork n(config());
    const auto initial=n.checkpointCommitted();
    const auto c=commands(n,10000.,30.);
    const double h=.25*n.maxDt();
    bool failed=false;
    try{n.trialFields();}catch(const std::logic_error&){failed=true;}
    require(failed,"trial sampler requires pending trial");
    const auto raw=n.trialLocalWindow(h,c,.5);
    const auto fields=n.trialFields();
    failed=false;
    try{n.committedFields();}catch(const std::logic_error&){failed=true;}
    require(failed&&n.time()==0.,"trial sampling does not publish");
    n.rollback();
    require(n.checkpointCommitted()==initial,"sampling rollback");
    const auto defect=estimateLocalError(n,h,c);
    require(defect.scaledDifference>0.,"nonzero adaptive test defect");
    LocalErrorControl strict{1e-14,1e-25,1e-25,.9,.2,2.,1e-12};
    failed=false;
    try{advanceLocalErrorControlled(n,h,c,strict,RetryPolicy{h,.5,0});}
    catch(const std::runtime_error&){failed=true;}
    require(failed&&!n.hasTrial()&&n.checkpointCommitted()==initial,"error rejection atomic");
    LocalErrorControl loose{1.,1.,1.,.9,.2,2.,1e6};
    const auto a=advanceLocalErrorControlled(n,h,c,loose,RetryPolicy{h,.5,0});
    require(a.acceptedDt==h&&a.rejectedAttempts==0&&a.result.estimate.withinTolerance&&
            a.result.accepted.step.outwardVolume==raw.step.outwardVolume&&n.time()==h,
            "accepted original full trial");
    const auto actual=n.committedFields();
    for(std::size_t k=0;k<actual.size();++k)
        require(actual[k].area==fields[k].area&&actual[k].flow==fields[k].flow,
                "exact full-path publication");
    n.restoreCommitted(initial);
    const auto retried=advanceLocalErrorControlled(n,2*n.maxDt(),c,loose,
                                                   RetryPolicy{1e-12,.5,12},.5,1);
    require(retried.rejectedAttempts>0&&retried.result.estimate.withinTolerance&&
            n.time()==retried.acceptedDt,"CFL budget retry accepted exactly once");

    CoupledNetwork loadedNet(config()),reference(config());
    std::vector<Outlet> loads{{{2e8,1e9,1e-9,10000.},10000.,0.},
                              {{0.,1e9,0.,10000.},10000.,0.}};
    auto expectedLoads=loads;
    const auto checkpoint=loadedNet.checkpointCommitted();
    const double step=.25*loadedNet.maxDt(),q=1e-7;
    failed=false;
    try{advanceLoadedLocalErrorControlled(loadedNet,loads,step,q,strict,RetryPolicy{step,.5,0});}
    catch(const std::runtime_error&){failed=true;}
    require(failed&&loadedNet.checkpointCommitted()==checkpoint&&
            loads[0].pc==10000.&&loads[0].q==0.&&loads[1].pc==10000.&&loads[1].q==0.,
            "loaded defect rejection atomic");
    const auto expected=advanceLoadedNetworkLocal(reference,expectedLoads,step,q);
    const auto result=advanceLoadedLocalErrorControlled(loadedNet,loads,step,q,loose,
                                                         RetryPolicy{step,.5,0});
    require(result.acceptedDt==step&&result.result.estimate.withinTolerance&&
            loadedNet.checkpointCommitted()==reference.checkpointCommitted()&&
            result.result.accepted.step.outwardVolume==expected.step.outwardVolume,
            "loaded full path replay equivalence");
    for(std::size_t k=0;k<loads.size();++k)
        require(loads[k].pc==expectedLoads[k].pc&&loads[k].q==expectedLoads[k].q,
                "load and network published together");
}
int main()try{
    native(false);native(true);loaded();waveformAndError();adaptiveAcceptance();
    std::cout<<"characteristic_csl\n";
    native(false,"characteristic_csl");
    loaded("characteristic_csl");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
