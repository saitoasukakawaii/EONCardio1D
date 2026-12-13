#include "eoncardio1d/RK4Coupling.hpp"
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;
namespace {
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void near(double a,double b,double tol,const char* why){check(std::isfinite(a)&&std::abs(a-b)<=tol,why);}
Config circuit(){
    Config c;c.rk4=true;
    Node storage;storage.name="C";storage.ep=0.5;storage.vinit=160.;c.nodes.push_back(storage);
    for(auto name:{"P1","P2"}){Node n;n.name=name;n.activation=Activation::pressure;n.pext=80.;c.nodes.push_back(n);}
    Branch r;r.name="R1";r.from="P1";r.to="C";r.r=0.4;c.branches.push_back(r);
    r.name="R2";r.from="C";r.to="P2";r.r=0.7;c.branches.push_back(r);
    return c;
}
const std::vector<PortInfo> ports{{7,"a",End::inlet},{9,"b",End::outlet}};
const std::vector<PressureBinding> bindings{{9,"P2"},{7,"P1"}};
}
int main() try {
    Cardio0DRK4Bridge bridge(circuit(),ports,bindings,0.0025);
    check(bridge.ports()==std::vector<std::size_t>{7,9},"port ordering");
    double pc=80.;
    // For the linear R-C problem, RK4 applies its scalar stability polynomial
    // exactly; each port's integrated flow follows from the pressure integral.
    constexpr double C=2.,R1=0.4,R2=0.7,h=0.01,hs=0.0025;
    const double rate=(1/R1+1/R2)/C,z=-rate*hs;
    const double G=1+z+z*z/2+z*z*z/6+z*z*z*z/24;
    for(int i=0;i<40;++i){
        const double p1=90+4*std::sin(i*.2),p2=65+3*std::cos(i*.3);
        const Vector pressure{pressureToSI(p1),pressureToSI(p2)};
        const double eq=(p1/R1+p2/R2)/(1/R1+1/R2),next=eq+(pc-eq)*std::pow(G,4);
        const double integratedPc=(h*(p1/R1+p2/R2)-C*(next-pc))/(1/R1+1/R2);
        const double v1=1e-6*(h*p1-integratedPc)/R1,v2=1e-6*(h*p2-integratedPc)/R2;
        const auto old=bridge.state();const double t=bridge.time();
        const auto trial=bridge.trialPressureWindow(h,pressure);
        check(trial.substeps==4,"RK4 equal subdivision");
        near(trial.volumeAfter,2e-6*next,2e-15,"RK4 analytic storage");
        near(trial.portInwardVolume[0],v1,2e-15,"RK-stage port 1 integral");
        near(trial.portInwardVolume[1],v2,2e-15,"opposite branch port 2 integral");
        near(trial.residual,0,2e-15,"0D independent mass balance");
        check(bridge.time()==t&&bridge.state().v==old.v&&bridge.state().q==old.q,"trial changed accepted state");
        bridge.rollback();check(!bridge.hasTrial(),"rollback did not clear trial");
        const auto replay=bridge.trialPressureWindow(h,pressure);
        check(replay.portInwardVolume==trial.portInwardVolume&&replay.volumeAfter==trial.volumeAfter,"RK4 replay not deterministic");
        bridge.commit();pc=next;
        near(bridge.state().p[0],pc,1e-9,"RK4 accepted pressure");
    }
    Cardio0DRK4Bridge limited(circuit(),ports,bindings,0.0025,1);
    bool failed=false;try{limited.trialPressureWindow(h,Vector{12000.,9000.});}catch(const std::runtime_error&){failed=true;}
    check(failed&&!limited.hasTrial()&&limited.time()==0.,"partial RK4 trial failed to roll back");
    auto extra=circuit();Node p;p.name="unbound";p.activation=Activation::pressure;extra.nodes.push_back(p);
    failed=false;try{Cardio0DRK4Bridge invalid(extra,ports,bindings,hs);}catch(const std::invalid_argument&){failed=true;}
    check(failed,"unbound pressure allowed");
    std::cout<<"RK4 bridge: analytic stage-integrated port flows, storage and rollback passed\n";
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
