#include "eoncardio1d/WaveformCoupling.hpp"
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;
namespace {
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
Config circuit(){Config c;c.rk4=true;Node a;a.name="C";a.ep=.5;a.vinit=160.;c.nodes.push_back(a);Node p;p.name="P";p.activation=Activation::pressure;p.pext=80.;c.nodes.push_back(p);Branch r;r.name="R";r.from="P";r.to="C";r.r=.4;c.branches.push_back(r);return c;}
const std::vector<PortInfo> ports{{1,"tube",End::inlet}};
const std::vector<PressureBinding> bindings{{1,"P"}};
// Exact solution of C dp/dt=(P(t)-p)/R, P(t)=80+10*t, p(0)=80.
// Forcing is smooth; independent reference is continuous, not a copy of RK4.
double exact(double t){return 80.+10.*(t-.8+.8*std::exp(-t/.8));}
double run(double h){
    Cardio0DRK4Bridge b(circuit(),ports,bindings,h);
    const double v0=b.volume();double momentMax=0.;
    for(int i=0;i<int(std::lround(1./h));++i){
        const double t=b.time();PressureWaveform p{{pressureToSI(80.+10.*(t+h/2))},{pressureToSI(5.*h)}};
        auto r=b.trialPressureWaveform(h,p,4);
        check(r.substeps==4&&b.time()==t,"shared grid or accepted clock changed");
        check(std::abs(r.residual)<1e-14,"RK4 waveform mass");
        const double w=p.center[0]*r.portInwardVolume[0]+p.amplitude[0]*r.portInwardMoment[0];
        check(std::abs(w-r.portInwardPressureWork[0])<1e-14,"waveform work identity");
        momentMax=std::max(momentMax,std::abs(r.portInwardMoment[0]));
        b.rollback();auto again=b.trialPressureWaveform(h,p,4);
        check(again.portInwardVolume==r.portInwardVolume&&again.portInwardMoment==r.portInwardMoment,"waveform replay");
        b.commit();
    }
    check(b.volume()>v0&&momentMax>0.,"no waveform response");
    return std::abs(b.state().p[0]-exact(1.));
}
// Smooth two-reservoir closed loop. Both sides use the real 0D RK4 kernel;
// the distributed-side adapter changes the outward sign only. This tests the
// coupled time algorithm independently of the 1D spatial discretization.
struct DistributedRC {
    Cardio0DRK4Bridge bridge;
    bool badMoment=false;
    explicit DistributedRC(double p):bridge([&]{auto c=circuit();c.nodes[0].vinit=2*p;return c;}(),::ports,bindings,.1){}
    const auto& ports()const{return ::ports;}
    double time()const{return bridge.time();}double volume()const{return bridge.volume();}
    double maxDt()const{return .1;}bool hasTrial()const{return bridge.hasTrial();}
    void rollback()noexcept{bridge.rollback();}void commitPrepared()noexcept{bridge.commitPrepared();}
    StepResult trialPressureWaveform(double h,const PressureWaveform& p,std::size_t n,double){
        auto b=bridge.trialPressureWaveform(h,p,n);
        StepResult r{};r.startTime=b.startTime;r.endTime=b.endTime;r.volumeBefore=b.volumeBefore;r.volumeAfter=b.volumeAfter;r.substeps=n;
        r.outwardVolume=-b.inwardVolume;r.volumeResidual=b.residual;r.ports.resize(1);
        auto& f=r.ports[0];f.node=1;f.meanPressure=p.center[0];f.outwardVolume=-b.portInwardVolume[0];
        f.outwardMoment=-b.portInwardMoment[0]+(badMoment?1e-7:0.);f.outwardPressureWork=-b.portInwardPressureWork[0];
        f.fluxState.dPressureDOutflow=-pressureToSI(.4)*1e6;return r;
    }
};
double coupled(double h){
    DistributedRC a(100.);auto c=circuit();c.nodes[0].vinit=120.;Cardio0DRK4Bridge b(c,ports,bindings,.1);
    PressureWaveform p{{pressureToSI(80.)},{0.}};const double initial=a.volume()+b.volume();
    for(int i=0;i<int(std::lround(1./h));++i){
        auto r=advanceWaveformClosedLoop(a,b,h,p,Vector{1e4},Vector{1e-4},.8,1e-11,1e-12);
        p=r.waveform;check(std::abs(a.volume()+b.volume()-initial)<1e-13,"coupled smooth mass");
    }
    // Equal compliance and resistances give a fixed mean pressure of 80;
    // the pressure difference obeys d(delta)/dt=-delta/(R*C).
    const double reference=80.+20.*std::exp(-1./.8);
    return std::abs(a.bridge.state().p[0]-reference);
}
}
int main()try{
    const double e0=run(.1),e1=run(.05),e2=run(.025);
    std::cout<<"smooth forced RC error mmHg: "<<e0<<' '<<e1<<' '<<e2<<" ratios: "<<e0/e1<<' '<<e1/e2<<'\n';
    check(e0/e1>3.8&&e1/e2>3.8&&e2<e1,"midpoint waveform forcing not second order");
    const double c0=coupled(.1),c1=coupled(.05),c2=coupled(.025);
    std::cout<<"smooth coupled RC error mmHg: "<<c0<<' '<<c1<<' '<<c2<<" ratios: "<<c0/c1<<' '<<c1/c2<<'\n';
    check(c1<c0&&c2<c1&&c0/c1>3.5&&c1/c2>3.5,"coupled smooth time convergence");
    DistributedRC a(100.);Cardio0DRK4Bridge zbridge(circuit(),ports,bindings,.1);a.badMoment=true;
    bool failure=false;try{advanceWaveformClosedLoop(a,zbridge,.02,{{10000.},{100.}},Vector{1e4},Vector{1e-4});}
    catch(const std::runtime_error&){failure=true;}
    check(failure&&!a.hasTrial()&&!zbridge.hasTrial()&&a.time()==0.&&zbridge.time()==0.,"corrupt waveform exchange committed");
    Cardio0DRK4Bridge b(circuit(),ports,bindings,.01);
    bool rejected=false;try{b.trialPressureWaveform(.1,{{10000.},{10.}},2);}catch(const std::runtime_error&){rejected=true;}
    check(rejected&&!b.hasTrial()&&b.time()==0.,"invalid shared step mutated state");
    check(waveformSubsteps(.1,.03)==4&&midpointCoordinate(0,4)==-.75&&midpointCoordinate(3,4)==.75,"shared grid geometry");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
