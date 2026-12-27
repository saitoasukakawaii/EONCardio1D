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
// A two-port passive linear load makes failures after the nonlinear solve
// independently injectable without changing the real 0D RK stages.
struct Load {
    double t=0.,v=.001,limit=1.;
    bool corrupt=false;
    std::optional<StepResult> trial;
    double time() const {return t;}
    double volume() const {return v;}
    const auto& ports() const {return ::ports;}
    bool hasTrial() const {return trial.has_value();}
    void rollback() noexcept {trial.reset();}
    void commitPrepared() noexcept {v=trial->volumeAfter;t=trial->endTime;trial.reset();}
    StepResult trialWindow(double dt,const std::vector<PortCommand>& commands,double) {
        rollback();
        if(dt>limit) throw std::runtime_error("trial duration exceeds test limit");
        StepResult result{};
        result.startTime=t;result.endTime=t+dt;result.volumeBefore=v;
        for(std::size_t j=0;j<commands.size();++j) {
            PortResult p{};
            p.node=commands[j].node;p.meanPressure=commands[j].value;
            p.outwardVolume=(pressureToSI((j?76.:84.)+5.*t)-p.meanPressure)*dt*1.e-8;
            p.outwardPressureWork=p.meanPressure*p.outwardVolume;
            result.outwardVolume+=p.outwardVolume;
            result.ports.push_back(p);
        }
        result.volumeAfter=v-result.outwardVolume+(corrupt?1.e-7:0.);
        trial=result;
        return result;
    }
};

struct FaultableBridge : Cardio0DRK4Bridge {
    using Cardio0DRK4Bridge::Cardio0DRK4Bridge;
    bool badWork=false;
    PressureTrial trialPressureWindow(double dt,const Vector& p) {
        auto result=Cardio0DRK4Bridge::trialPressureWindow(dt,p);
        if(badWork) result.portInwardPressureWork[1]+=1.e-6;
        return result;
    }
};
void testHistory() {
    Load one;
    FaultableBridge zero(circuit(),ports,bindings,0.0025);
    PressureInterface history;
    history.method=PressureMethod::broyden;
    auto p=zero.portPressures();
    Vector ps(2,1.e4),qs(2,1.e-5);
    auto advance=[&](double h) {
        auto step=advancePressureClosedLoop(one,zero,h,p,ps,qs,.8,1.e-10,1.e-12,&history);
        p=step.nonlinear.x;
        check(std::abs(step.totalResidual)<1.e-12 && one.time()==zero.time(),"pressure solve commit");
    };
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians==1 && !history.matrix.empty(),"cold pressure start");
    advance(.01);
    check(history.stats.reused && !history.stats.jacobians && history.stats.evaluations<=4,"warm pressure start");
    const auto previous=history;
    const auto v=one.volume(),v0=zero.volume();
    one.corrupt=true;
    bool failed=false;
    try {advance(.01);} catch(const std::runtime_error&){failed=true;}
    check(failed && !one.hasTrial() && !zero.hasTrial() && v==one.volume() && v0==zero.volume() &&
          one.time()==previous.endTime && zero.time()==previous.endTime &&
          previous.matrix==history.matrix && previous.endTime==history.endTime &&
          history.stats.evaluations==previous.stats.evaluations,"failed audit leaked state or history");
    one.corrupt=false;
    zero.badWork=true;
    failed=false;
    try {advance(.01);} catch(const std::runtime_error&){failed=true;}
    check(failed && !one.hasTrial() && !zero.hasTrial() && v==one.volume() && v0==zero.volume() &&
          one.time()==previous.endTime && zero.time()==previous.endTime &&
          previous.matrix==history.matrix && previous.endTime==history.endTime,"corrupted 0D pressure work");
    zero.badWork=false;
    ps[0]*=2.;
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians,"changed pressure scale reused matrix");
    qs[0]*=3.;
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians,"changed flow scale reused matrix");
    std::swap(history.ports[0],history.ports[1]);
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians,"other port order reused matrix");
    history.endTime-=1.e-5;
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians,"noncontiguous window reused matrix");
    history.reset();
    advance(.01);
    check(!history.stats.reused && history.stats.jacobians,"reset did not force refresh");
    one.limit=.005;
    const auto accepted=advancePressureClosedLoopAdaptive(one,zero,.01,p,ps,qs,{},.8,1.e-10,1.e-12,&history);
    check(accepted.rejectedAttempts==1 && accepted.acceptedDt==.005 && history.dt==.005 &&
          !history.stats.reused && history.stats.jacobians && history.endTime==one.time(),
          "retry reused incompatible time step");
    p=accepted.result.nonlinear.x;
    // An unusable externally supplied seed triggers the full Newton safeguard.
    history.matrix[0][0]=std::numeric_limits<double>::infinity();
    advance(.005);
    check(history.stats.fallbackNewton && history.matrix.empty() && history.stats.jacobians,
          "unusable history was published after Newton fallback");
}
}
int main() try {
    testHistory();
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
