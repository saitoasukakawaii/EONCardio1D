// JUNCTION-04: native two-vessel transient, using production node dispatch
// and finite-volume stepping. Raw face/inventory records are independently
// audited by audit_stenosis_network.py; no fitted or literature parameters.
#include "VesselPlan.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace {
constexpr double period=.2, duration=.4, restDuration=.01, amplitude=400.;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
long double volume(const Artery& v){
    long double sum=0.;
    for(double a:v.Aold)sum+=static_cast<long double>(a)*v.dx;
    return sum;
}
double facePressure(const Artery& v,bool distal,double a){
    const int f=distal?v.M:0, cell=distal?v.M-1:0;
    return v.getPressure(a,v.A0Interface[f],v.betaInterface[f],v.Pext[cell],v.Pdiastole);
}
void run(std::ostream& out,int cells,double severity,bool rest,bool parallel){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 0.2, Ccfl: 0.2}
network:
  - {label: upstream, sn: 1, tn: 2, L: 0.03, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., stenosis: true, Ls: 0.006}
  - {label: downstream, sn: 2, tn: 3, L: 0.03, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., outletType: reflection, RT: 0.}
)");
    cfg["network"][0]["stenosis rate"]=severity;
    for(int k=0;k<2;++k)cfg["network"][k]["M"]=cells;
    VesselPlan plan(cfg);
    std::vector<NetNode> nodes;
    makeTopology(cfg["network"],nodes);
    setJunctionsType(cfg,nodes);
    check(nodes.size()==3&&nodes[1].boundaryType==NodeBase::STENOSIS,"stenosis topology/dispatch missing");
    nodes[0].boundaryType=NodeBase::COUPLED; // inlet solved from the prescribed waveform below
    nodes[2].boundaryType=NodeBase::REFLECTION;
    auto& p=*plan.view().at(0);auto& d=*plan.view().at(1);
    d.initialReflection(cfg["network"][1]);
    auto& n=nodes[1];
    const double end=rest?restDuration:duration;
    TimeInfo clock{};clock.Period=period;clock.CFL=.2;clock.FinalTime=end;
    double time=0.;
    for(int step=0;time<end;++step){
        check(step<100000,"transient step budget exceeded");
        const double limit=getMinDtGlobal(plan.data(),2);
        const double h=std::min(.2*limit,end-time);
        check(std::isfinite(h)&&h>0.&&time+h>time,"invalid time increment");
        const double next=h==end-time?end:time+h;
        clock.step=step+1;clock.dt=h;clock.tstart=next;
        const auto vp0=volume(p),vd0=volume(d);
        const double old=n.Qold;
        const double inlet=rest?0.:amplitude*std::sin(2.*std::numbers::pi*(time+.5*h)/period);
        auto boundaries=[&]{
            solveInletP(p,inlet,h,time+.5*h,1);
            solveNodesInTeam(plan.data(),nodes,clock,{},true);
        };
        if(parallel)plan.advanceOneStepChecked(h,boundaries);
        else plan.advanceOneStepSerial(h,boundaries);
        plan.validateState(clock);
        double minArea=std::numeric_limits<double>::infinity();
        for(auto* v:plan.view())for(int j=0;j<v->M;++j){
            check(std::isfinite(v->Aold[j])&&v->Aold[j]>0.&&std::isfinite(v->Qold[j]),"invalid cell state");
            minArea=std::min(minArea,v->Aold[j]);
        }
        out<<cells<<','<<severity<<','<<rest<<','<<step<<','<<time<<','<<next<<','<<h<<','<<limit<<','
           <<inlet<<','<<old<<','<<n.Qold<<','<<p.QMStar<<','<<d.Q0Star<<','<<p.AMStar<<','<<d.A0Star<<','
           <<facePressure(p,true,p.AMStar)<<','<<facePressure(d,false,d.A0Star)<<','<<p.Q0Star<<','<<d.QMStar<<','
           <<vp0<<','<<volume(p)<<','<<vd0<<','<<volume(d)<<','<<n.coef1<<','<<n.coef2<<','<<n.coef3<<','<<minArea<<'\n';
        check(bool(out),"failed to write raw receipt");
        time=next;
    }
}
}
int main(int argc,char** argv)try{
    check(argc==3,"usage: stenosis-network-check receipt.csv serial|parallel");
    const std::string lane=argv[2];check(lane=="serial"||lane=="parallel","unknown lane");
    std::ofstream out(argv[1]);check(bool(out),"cannot open receipt");
    out<<std::setprecision(17)
       <<"cells,severity,rest,step,t0,t1,dt,cfl_limit,inlet_pa,q_history_before,q_history_after,q_up,q_down,a_up,a_down,p_up,p_down,q_in,q_out,v_up_before,v_up_after,v_down_before,v_down_after,k1,k2,k3,min_area\n";
    run(out,12,.8,true,lane=="parallel");
    for(int cells:{12,24})for(double severity:{.5,.8})run(out,cells,severity,false,lane=="parallel");
    out.close();check(bool(out),"receipt close failed");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
