#include "eoncardio1d/Cardio0DBridge.hpp"
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;
namespace {
void check(bool condition,const char* message) {if(!condition) throw std::runtime_error(message);}
void near(double value,double reference,double absolute,double relative,const char* message) {
    check(std::isfinite(value) && std::abs(value-reference)<=absolute+relative*std::abs(reference),message);
}
constexpr double compliance=2., pressure0=80., R1=0.4, R2=0.7;
Config circuit() {
    Config cfg;
    Node c;c.name="C";c.ep=1./compliance;c.vinit=pressure0*compliance;
    cfg.nodes.push_back(c);
    for(auto name:{"J1","J2"}) {Node j;j.name=name;j.activation=Activation::junction;cfg.nodes.push_back(j);}
    Branch e;e.name="R1";e.from="J1";e.to="C";e.r=R1;cfg.branches.push_back(e);
    e.name="R2";e.from="J2";e.r=R2;cfg.branches.push_back(e);
    return cfg;
}
const std::vector<PortInfo> ports{{11,"a",End::inlet},{24,"b",End::outlet}};
const std::vector<JunctionBinding> bindings{{24,"J2"},{11,"J1"}};
}
int main() try {
    Cardio0DBridge bridge(circuit(),ports,bindings);
    check(bridge.ports()==std::vector<std::size_t>{11,24},"port order independent of binding order");
    near(bridge.volume(),1e-6*pressure0*compliance,1e-15,1e-12,"initial volume");
    double pc=pressure0;
    for(int step=0;step<80;++step) {
        const double h=0.01;
        const Vector q{flowToSI(10.*std::cos(step*0.17)),flowToSI(-4.+2.*std::sin(step*0.1))};
        const auto old=bridge.state();const double t=bridge.time(),V=bridge.volume();
        const double q1=flowToMlPerSecond(q[0]),q2=flowToMlPerSecond(q[1]);
        const double next=pc+h*(q1+q2)/compliance;
        auto trial=bridge.trialStep(h,q);
        near(trial.pressure[0],pressureToSI(next+R1*q1),1e-6,1e-10,"analytical J1 pressure");
        near(trial.pressure[1],pressureToSI(next+R2*q2),1e-6,1e-10,"analytical J2 pressure");
        near(trial.volumeAfter,1e-6*compliance*next,1e-14,1e-10,"analytical stored volume");
        near(trial.residual,0.,1e-13,0.,"0D mass residual");
        check(bridge.time()==t && bridge.volume()==V && bridge.state().p==old.p && bridge.state().v==old.v && bridge.state().q==old.q,"trial altered committed state");
        if(step==0) {
            const auto J=responseJacobian(q,Vector(2,1e-6),[&](const Vector& x){return bridge.trialStep(h,x).pressure;});
            const double factor=pressureToSI(1.)*1e6;
            const Matrix expected{{factor*(R1+h/compliance),factor*h/compliance},{factor*h/compliance,factor*(R2+h/compliance)}};
            for(int i=0;i<2;++i)for(int j=0;j<2;++j)near(J[i][j],expected[i][j],100.,2e-6,"actual 0D multiport response");
        }
        bridge.rollback();
        check(!bridge.hasTrial() && bridge.time()==t && bridge.state().p==old.p,"rollback changed state");
        const auto replay=bridge.trialStep(h,q);
        check(replay.pressure==trial.pressure && replay.volumeAfter==trial.volumeAfter,"trial not reproducible");
        bridge.commit(); pc=next;
        check(!bridge.hasTrial() && bridge.time()==t+h,"commit did not advance time");
        near(bridge.state().v[0],compliance*pc,1e-9,1e-10,"committed volume");
    }
    auto invalid=[&](const Config& cfg,const std::vector<PortInfo>& p,const std::vector<JunctionBinding>& b){
        bool caught=false;try {Cardio0DBridge test(cfg,p,b);}catch(const std::invalid_argument&){caught=true;}
        check(caught,"invalid topology accepted");
    };
    auto dup=ports;dup[1].node=dup[0].node;invalid(circuit(),dup,bindings);
    invalid(circuit(),ports,{{11,"J1"},{24,"J1"}});
    auto rk=circuit();rk.rk4=true;invalid(rk,ports,bindings);
    std::cout<<"Production EONCardio0D BE bridge: 80 steps, analytic pressure/storage/Jacobian and transaction checks passed\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
