// Smooth, genuinely nonlinear, inviscid simple waves on either branch of
// the elastic venous law. Spilimbergo, Toro & Müller (2021), Eqs. 2.2-2.4.
// Independent quadrature and characteristics, no production wall routines.
#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/TimeGrid.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
using namespace eon::cardio1d;
constexpr double pi=std::numbers::pi, radius=.01, length=.1, area0=pi*radius*radius;
constexpr double stiffness=40., external=200., density=1060.;
constexpr double start=.04, duration=.46, last=.90;
struct State { double area, flow; };
struct Wave {
    double ratio, amplitude;
    // The independent variable z=log(A/A_rest) avoids division by area
    // in the invariant integral. Time units below are length / rest speed.
    double speed(double z) const {
        const double r=ratio*std::exp(z);
        return std::sqrt(stiffness*(10.*std::pow(r,10.)+1.5*std::pow(r,-1.5))/density);
    }
    double trace(double time) const {
        if(time<=start || time>=start+duration) return 0.;
        const double s=std::sin(pi*(time-start)/duration);
        return amplitude*s*s*s*s;
    }
    double pressure(double time) const {
        const double r=ratio*std::exp(trace(time));
        return external+stiffness*(std::pow(r,10.)-std::pow(r,-1.5));
    }
    static constexpr std::array abscissa{.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975362};
    static constexpr std::array weight{.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    double velocity(double z) const {
        double sum=0.;
        for(std::size_t i=0;i<weight.size();++i) {
            const double x=.5*z*abscissa[i];
            sum+=weight[i]*(speed(.5*z-x)+speed(.5*z+x));
        }
        return .5*z*sum;
    }
    void check() const {
        // Bound d(t_arrival)/d(tau) on 0<=x/L<=1, no sampling of
        // characteristics. c has one minimum, and d(u+c)/dz divided by
        // c increases from 1/4 to 6. |d sin^4(s)/ds| <= 3 sqrt(3)/4.
        const double lo=std::min(0.,amplitude),hi=std::max(0.,amplitude);
        const double turn=std::log(.0225)/11.5-std::log(ratio);
        const double cmin=speed(std::clamp(turn,lo,hi));
        const double cmax=std::max(speed(lo),speed(hi));
        const double power=std::pow(ratio*std::exp(hi),11.5);
        const double factor=(60.*power+.375)/(10.*power+1.5);
        const double rate=.75*std::sqrt(3.)*pi*std::abs(amplitude)/duration;
        const double lambdaMin=cmin+lo*cmax;
        if(!(std::abs(amplitude)*cmax<cmin && speed(0.)*factor*cmax*rate<lambdaMin*lambdaMin))
            throw std::runtime_error("cannot exclude intersecting characteristics");
    }
    State exact(double x,double time) const {
        const double shifted=time-x;
        if(shifted<=start || shifted>=start+duration) return {area0*ratio,0.};
        double lo=start,hi=start+duration;
        const double travel=x*speed(0.);
        for(int i=0;i<52;++i) {
            const double tau=.5*(lo+hi);
            const double z=trace(tau);
            if(tau+travel/(velocity(z)+speed(z))<time) lo=tau;
            else hi=tau;
        }
        const double z=trace(.5*(lo+hi)),a=area0*ratio*std::exp(z);
        return {a,a*velocity(z)};
    }
    State mean(int j,int cells,double time,int panels) const {
        State result{};
        for(int k=0;k<panels;++k) for(std::size_t i=0;i<weight.size();++i) for(int sign:{-1,1}) {
            const double x=(j+(k+.5*(1.+sign*abscissa[i]))/panels)/cells;
            const auto v=exact(x,time);
            result.area+=.5*weight[i]*v.area/panels;
            result.flow+=.5*weight[i]*v.flow/panels;
        }
        return result;
    }
};

struct Error {
    double area=0., flow=0., ref=0., mass=0.;
    void update(const VesselSnapshot& v,const Wave& wave,double time,bool reverse) {
        const auto n=static_cast<int>(v.area.size());
        double ea=0.,eq=0.,ra=0.,rq=0.,qa=0.,qq=0.;
        const auto sq=[](double x){return x*x;};
        for(int j=0;j<n;++j) {
            const auto a=wave.mean(j,n,time,2),b=wave.mean(j,n,time,4);
            const int k=reverse?n-1-j:j;
            ea+=sq(v.area[k]-b.area);
            eq+=sq((reverse?-v.flow[k]:v.flow[k])-b.flow);
            ra+=sq(b.area-area0*wave.ratio);
            rq+=sq(b.flow);
            qa+=sq(a.area-b.area);
            qq+=sq(a.flow-b.flow);
        }
        if(!(ra>0. && rq>0. && std::isfinite(ea+eq+qa+qq)))
            throw std::runtime_error("invalid wave reference or native solution");
        area=std::max(area,std::sqrt(ea/ra));
        flow=std::max(flow,std::sqrt(eq/rq));
        ref=std::max({ref,std::sqrt(qa/ra),std::sqrt(qq/rq)});
    }
};

Error simulate(Wave wave,int n,bool csl,bool reverse) {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0., sigma: 0.5}
solver: {Period: 1., Ccfl: 0.7}
network:
- {label: test, sn: 1, tn: 2, Pd: 0., inlet: external, outletType: external, vesselType: vein}
)");
    auto vessel=cfg["network"][0];
    vessel["K"]=stiffness;vessel["Pext"]=external;vessel["Pinit"]=wave.pressure(0.);
    vessel["R0"]=radius;vessel["L"]=length;vessel["M"]=n;
    vessel["reconstruction"]=csl?"characteristic_csl":"mc";
    CoupledNetwork net(cfg);
    const double initial=net.volume(), unit=length/wave.speed(0.);
    double volume=0.;
    Error e;
    for(double target:{.3,.6,last}) {
        while(net.time()<target*unit) {
            const double h=stepToPhase(net.time(),target*unit,.8*net.maxDt());
            const double drive=wave.pressure((net.time()+.5*h)/unit), rest=wave.pressure(0.);
            const std::array cmd{PortCommand{1,Control::pressure,reverse?rest:drive},
                                 PortCommand{2,Control::pressure,reverse?drive:rest}};
            const auto step=net.trialStep(h,cmd);
            volume+=step.outwardVolume;
            net.commit();
            e.mass=std::max(e.mass,std::abs(net.volume()-initial+volume));
        }
        e.update(net.committedFields().front(),wave,target,reverse);
    }
    std::cout<<std::setprecision(10)<<"ratio="<<wave.ratio<<" dz="<<wave.amplitude<<" cells="<<n
        <<" csl="<<csl<<" reverse="<<reverse<<" area_L2="<<e.area<<" flow_L2="<<e.flow
        <<" quadrature="<<e.ref<<" drift="<<e.mass<<'\n';
    if(e.ref>1.e-7 || e.mass>1.e-15) throw std::runtime_error("unresolved quadrature or volume drift");
    return e;
}
} // namespace

int main() try {
    for(auto wave:{Wave{.5,.08},Wave{1.32,.012},Wave{.5,-.08},Wave{1.32,-.012}}) {
        wave.check();
        for(bool csl:{false,true}) {
            Error previous;
            for(int n:{40,80,160}) {
                const auto e=simulate(wave,n,csl,false);
                if(n>40 && (e.area>=previous.area || e.flow>=previous.flow))
                    throw std::runtime_error("wave error did not decrease");
                previous=e;
            }
            // Local regression limits on perturbations, not physiological criteria.
            const double limit=csl?1.e-3:1.e-2;
            if(previous.flow>=limit || previous.area>=limit)
                throw std::runtime_error("unresolved venous wave");
            const auto mirror=simulate(wave,160,csl,true);
            if(std::abs(previous.flow-mirror.flow)>1.e-9 || std::abs(previous.area-mirror.area)>1.e-9)
                throw std::runtime_error("reverse wave mismatch");
        }
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
