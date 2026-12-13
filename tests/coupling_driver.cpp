#include "eoncardio1d/ClosedLoop.hpp"
#include <iostream>
#include <optional>
#include <numeric>
using namespace eon::cardio1d;
void check(bool ok,const char* message) {if(!ok) throw std::runtime_error(message);}
// Independent affine hydraulic reference with positive/negative flow,
// off-diagonal pressure response, and exact endpoint volume balance.
struct DistributedMock {
    std::vector<PortInfo> ids{{1,"tube",End::inlet},{2,"tube",End::outlet}};
    double t=0,V=1e-4, ceiling=0.04;
    int commits=0, attempts=0;
    bool badVolume=false, badWork=false, badAggregate=false, badPort=false;
    std::optional<StepResult> pending;
    const auto& ports() const {return ids;}
    double time() const {return t;}
    double volume() const {return V;}
    bool hasTrial() const {return pending.has_value();}
    void rollback() noexcept {pending.reset();}
    void commitPrepared() noexcept {t=pending->endTime;V=pending->volumeAfter;pending.reset();++commits;}
    StepResult trialWindow(double h,std::span<const PortCommand> c,double) {
        rollback(); ++attempts;
        if(h>ceiling) throw std::runtime_error("synthetic CFL rejection");
        check(c.size()==2 && c[0].node==1 && c[1].node==2,"port order");
        const double q=c[0].value,r=c[1].value;
        const Vector p{10000.-2e9*q+0.5e9*r,9000.+0.7e9*q-3e9*r};
        StepResult a{};a.startTime=t;a.endTime=t+h;a.volumeBefore=V;
        a.outwardVolume=h*(q+r)+(badAggregate?1e-6:0.);a.volumeAfter=V-a.outwardVolume+(badVolume?1e-6:0.);
        a.volumeResidual=0.; // deliberately false if badVolume set
        a.ports.resize(2);
        for(std::size_t k=0;k<2;++k) {
            auto& v=a.ports[k];v.node=ids[k].node;v.meanPressure=p[k];
            v.outwardVolume=h*c[k].value+(badPort?(k==0?1e-12:-1e-12):0.);
            v.outwardPressureWork=v.meanPressure*v.outwardVolume+(badWork?1e-5:0.);
        }
        pending=a;return a;
    }
};
struct LumpedMock {
    std::vector<std::size_t> ids{1,2}; double t=0,V=2e-4, pendingTime=0;
    int commits=0;
    bool reject=false, badAggregate=false;
    std::optional<LumpedTrial> pending;
    const auto& ports() const {return ids;}
    double time() const {return t;}
    double volume() const {return V;}
    bool hasTrial() const {return pending.has_value();}
    void rollback() noexcept {pending.reset();}
    void commitPrepared() noexcept {t=pendingTime;V=pending->volumeAfter;pending.reset();++commits;}
    LumpedTrial trialStep(double h,const Vector& q) {
        rollback();
        if(reject) throw std::runtime_error("synthetic lumped reject");
        LumpedTrial b{}; b.volumeBefore=V;b.inwardVolume=h*(q[0]+q[1])+(badAggregate?1e-6:0.);b.volumeAfter=V+b.inwardVolume;
        b.pressure={15000.+1e9*q[0],6500.+2e9*q[1]};
        pending=b;pendingTime=t+h;return b;
    }
};
int main() try {
    DistributedMock a;LumpedMock b;
    const Vector guess(2,0.),qs(2,1e-6),ps(2,1e4);
    const double V=a.V+b.V;
    // Independent analytical solution of [-3,.5; .7,-5] * 1e9 * Q = [5000,-2500].
    const double expected1=(-5.*5000.-0.5*(-2500.))/(14.65e9);
    const double expected2=(-0.7*5000.-3.*(-2500.))/(14.65e9);
    auto r=advanceClosedLoopAdaptive(a,b,0.125,guess,qs,ps);
    check(r.rejectedAttempts==2 && r.acceptedDt==0.03125,"bounded retry");
    check(a.commits==1 && b.commits==1 && a.t==b.t && a.t==r.acceptedDt,"atomic accepted window");
    check(std::abs(r.result.nonlinear.x[0]-expected1)<1e-13 &&
          std::abs(r.result.nonlinear.x[1]-expected2)<1e-13,"analytic two-port root");
    check(std::abs(a.V+b.V-V)<1e-15 && std::abs(r.result.totalResidual)<1e-15 &&
          r.result.pressureWorkResidual<1e-10,"volume/static work closure");
    a.badVolume=true;
    bool failed=false; const double t=a.t, va=a.V,vb=b.V;
    try {advanceClosedLoop(a,b,0.01,guess,qs,ps);}catch(const std::runtime_error&){failed=true;}
    check(failed && !a.hasTrial() && !b.hasTrial() && a.t==t && b.t==t && a.V==va && b.V==vb &&
          a.commits==1 && b.commits==1,"independent conservation rejection");
    a.badVolume=false;b.reject=true;failed=false;
    try {advanceClosedLoop(a,b,0.01,guess,qs,ps);}catch(const std::runtime_error&){failed=true;}
    check(failed && !a.hasTrial() && !b.hasTrial() && a.t==t && b.t==t,"second-domain failure rollback");
    b.reject=false;
    for(int k=0;k<3;++k) {
        a.badWork=k==0; a.badAggregate=b.badAggregate=k==1; a.badPort=k==2;
        failed=false;
        try {advanceClosedLoop(a,b,0.01,guess,qs,ps);}catch(const std::runtime_error&){failed=true;}
        check(failed && !a.hasTrial() && !b.hasTrial() && a.t==t && b.t==t && a.V==va && b.V==vb &&
              a.commits==1 && b.commits==1,"bad exchange must not commit");
    }
    a.badWork=a.badAggregate=a.badPort=b.badAggregate=false;
    failed=false;
    try {advanceClosedLoop(a,b,0.01,Vector{0.},qs,ps);}catch(const std::invalid_argument&){failed=true;}
    check(failed && !a.hasTrial() && !b.hasTrial() && a.commits==1 && b.commits==1,"bad port dimension");
    std::cout<<"coupling driver checks passed\n";return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
