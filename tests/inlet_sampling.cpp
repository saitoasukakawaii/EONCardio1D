#include "VesselPlan.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
using Sampling=NetNode::InletSampling;
void check(bool ok, const char* msg) { if(!ok)throw std::runtime_error(msg); }

void quadrature() {
    NetNode inlet;
    inlet.increasingProfile=true;
    inlet.profileData={{0.,.25,.75},{1.,3.,-1.}};
    auto mean=[&](double t,double h) {return inlet.meanInletFlow(t,h,1.);};
    // Last interval wraps linearly from -1 to 1. The average over a
    // full period is .25*2 + .5*1 + .25*0 = 1, for every start phase.
    for(double end:{.1,.25,.75,.999,1.,1.5,1234567.125})
        check(std::abs(mean(end,1.)-1.)<2.e-14,"period integral");
    check(std::abs(mean(1.125,.25)-1.)<1.e-15,"crossing the wrap");
    check(std::abs(mean(.25,.5)-1.)<1.e-15,"negative start");
    check(std::abs(mean(.625,.25)-1.)<1.e-15,"single segment");
    // The left limit at T need not equal the right limit at zero.
    inlet.profileData={{0.,1.},{0.,2.}};
    check(std::abs(mean(17.,.125)-1.875)<1.e-14,"vertical periodic reset");
    check(std::abs(mean(17.125,.25)-1.)<1.e-14,"straddling reset");
    check(std::abs(mean(.75,1.e-18)-1.5)<1.e-14,"sub-ulp local duration");
    inlet.profileData={{0.},{-7.}};
    check(mean(7.,.121)==-7.,"constant profile");
    for(double dt:{0.,-1.,1.1}) {
        bool rejected=false;
        try { (void)mean(1.,dt); } catch(const std::invalid_argument&) {rejected=true;}
        check(rejected,"accepted invalid interval");
    }
}

void pulse(bool fixed,Sampling mode) {
    const auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004}
solver: {Period: 0.001, Ccfl: 0.6}
network:
  - {label: pipe, sn: 1, tn: 2, L: 0.24, M: 16, R0: 0.003, E: 600000, h0: 0.0003,
     inlet: Q, outletType: reflection, RT: 1., reconstruction: mc, wellBalancedArtery: true}
)");
    std::vector<NetNode> nodes;
    makeTopology(cfg["network"],nodes);
    VesselPlan plan(cfg);
    auto& v=*plan.data()[0];
    auto& inlet=nodes[0];
    inlet.increasingProfile=true;
    inlet.inletSampling=mode;
    inlet.boundaryType=NodeBase::FLOW;
    // Both 20 us pulses fall between the end and midpoint samples of
    // the uniform 125 us step. The net volume is +3e-10 m^3 per beat.
    inlet.profileData={{0.,1.e-5,2.e-5,3.e-5,.00033,.00034,.00035,.00097},
                       {0.,0.,4.e-5,0.,0.,-1.e-5,0.,0.}};
    nodes[1].boundaryType=NodeBase::REFLECTION;
    v.RT=1.;
    TimeInfo clock{};
    clock.Period=.001;clock.CFL=.6;clock.tmstps=8;clock.dt=clock.Period/clock.tmstps;
    auto volume=[&] {
        long double total=0.;
        for(double a:v.Aold) total+=static_cast<long double>(v.dx)*a;
        return total;
    };
    const auto start=volume();
    long double delivered=0.;
    while(clock.cycle<4) {
        const bool complete=plan.advanceClock(clock,fixed);
        plan.advanceOneStep(clock,nodes);
        delivered+=clock.dt*v.Q0Star;
        check(v.QMStar==0.,"closed end leaked");
        check(std::abs(volume()-start-delivered)<2.e-18,"tube volume accounting");
        if(complete) {
            const double expected=mode==Sampling::mean?3.e-10*clock.cycle:0.;
            check(std::abs(delivered-expected)<2.e-21,"missed flow area");
        }
    }
    std::cout<<"fixed="<<fixed<<" mode="<<static_cast<int>(mode)
             <<" steps="<<clock.step<<" integrated_m3="<<double(delivered)
             <<" volume_error_m3="<<double(volume()-start-delivered)<<'\n';
}
} // namespace

int main() try {
    std::cout<<std::setprecision(12);
    quadrature();
    for(auto mode:{Sampling::end,Sampling::midpoint,Sampling::mean})pulse(true,mode);
    pulse(false,Sampling::mean);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
