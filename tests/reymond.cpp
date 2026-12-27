#include "eoncardio1d/ReymondFlow.hpp"
#include "../ReymondNodal.hpp"
#include "eoncardio1d/ReymondHeart.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

using namespace eon::cardio1d::reymond;

namespace {
using Complex=std::complex<double>;
constexpr double pi=std::numbers::pi;

void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}
template<class F> void rejects(F fn) {
    try { fn(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("invalid Reymond argument accepted");
}

// With x=i*alpha^2, use the Bessel continued fraction for
// G(x)=sqrt(x)*I1(sqrt(x))/I2(sqrt(x)), independently of the pole table.
Complex gain(Complex x) {
    Complex z{};
    for (int j=240; j>=3; --j) z=x/(2.*j+z);
    return 4.+z;
}

void frustum() {
    constexpr double mu=.004,length=.12;
    double worst=0.,jac=0.;
    for (double ratio : {.2,.5,.999999,1.,2.,4.}) {
        const double rl=.002, rr=ratio*rl;
        const auto law=[](double r, double p) {
            const double a=pi*r*r;
            return WallState{a*(1.+2.e-5*p),a,a*2.e-5};
        };
        for (auto flows : {std::array{2.e-6,2.e-6},std::array{-1.e-6,3.e-6},std::array{1.e-6,-1.e-6}}) {
            auto row=[&](const std::array<double,4>& x) {
                return conicalFriction(length,mu,law(rl,x[0]),law(rr,x[1]),x[2],x[3]);
            };
            std::array<double,4> x={0.,0.,flows[0],flows[1]};
            const auto z=row(x);
            const std::array grad={z.pL,z.pR,z.qL,z.qR};
            // Integrate the original resistance density independently.
            double sum=0.;
            constexpr int n=4096;
            for (int j=0;j<=n;++j) {
                const double t=double(j)/n, r=std::lerp(rl,rr,t);
                sum+=(j==0 || j==n ? 1. : j%2 ? 4. : 2.)*std::lerp(x[2],x[3],t)/(r*r*r*r);
            }
            const double truth=sum*length*8.*mu/(3.*n*pi);
            worst=std::max(worst,std::abs(z.residual-truth)/std::max(1.,std::abs(truth)));
            for (std::size_t j=0; j<x.size(); ++j) {
                auto a=x,b=x;
                const double h=j<2 ? .25 : 1.e-10;
                a[j]+=h;
                b[j]-=h;
                const double fd=(row(a).residual-row(b).residual)/(2.*h);
                jac=std::max(jac,std::abs(fd-grad[j])/std::max(1.,std::abs(grad[j])));
            }
        }
    }
    std::cout<<"conical integral "<<worst<<", tangent "<<jac<<'\n';
    check(worst<1.e-10 && jac<1.e-8,"conical friction or tangent");
}

void tangents() {
    double worst=0.;
    const std::array profiles={Profile::parabolic,Profile::womersley};
    const double rl=.007, rr=.0035;
    for (bool local : {false,true}) for (auto shear : profiles) for (auto flux : profiles) {
        Settings s;
        s.instantaneousParabolic=local;
        s.shear=shear;
        s.convection=flux;
        Wall wl(rl,.004/mmHg,.07,0.), wr(rr,.0025/mmHg,.1,15.*mmHg);
        wl.initialize(80.*mmHg);
        wr.initialize(105.*mmHg);
        const CreepRule rule(s.dt);
        wl.prepare(rule);
        wr.prepare(rule);
        FlowHistory fl(s,rl,2.e-5), fr(s,rr,-5.e-6);
        const double k=1.5/s.dt;
        auto row=[&](const std::array<double,4>& x) {
            const auto l=wl.evaluate(x[0]), r=wr.evaluate(x[1]);
            const End a{l,fl.evaluate(x[2],l),rl,k*(x[2]-2.e-5)};
            const End b{r,fr.evaluate(x[3],r),rr,k*(x[3]+5.e-6)};
            return momentum(s.rho,.005,k,x[0]-x[1],a,b);
        };
        std::array<double,4> x={127.*mmHg,92.*mmHg,3.e-5,-8.e-6};
        const auto v=row(x);
        const std::array<double,4> grad={v.pL,v.pR,v.qL,v.qR};
        for (std::size_t j=0; j<x.size(); ++j) {
            auto a=x,b=x;
            const double h=1.e-5*std::abs(x[j]);
            a[j]+=h;
            b[j]-=h;
            const double fd=(row(a).residual-row(b).residual)/(2.*h);
            worst=std::max(worst,std::abs(fd/grad[j]-1.));
        }
    }
    std::cout<<"momentum tangent error "<<worst<<'\n';
    check(worst<2.e-8,"pressure and flow tangents in mixed profiles");
}

void wall() {
    const CreepRule rule(.0002);
    double maxError=0.;
    for (double f : {0.,.1,.5,1.25,7.,31.,80.,200.,500.,1000.,3000.}) {
        const Complex s(0.,2.*pi*f);
        const auto exact=std::log((s+1./CreepRule::fast)/(s+1./CreepRule::slow));
        Complex val{};
        for (const auto& r : rule.modes) val+=r.weight/(1.+s*r.tau);
        maxError=std::max(maxError,std::abs((val-exact)/exact));
    }
    std::cout<<"creep frequency error "<<maxError<<'\n';
    check(maxError<3.e-9,"creep quadrature");
    Wall tube(.0012,.0012/mmHg,.32,15.*mmHg);
    const double a0=pi*.0012*.0012;
    auto z=tube.initialize(115.*mmHg);
    check(std::abs(z.area/a0-1.)<1.e-14,"CSF reference");
    for (int j=0; j<8000; ++j) {
        tube.prepare(rule);
        const double p=(95.+33.*std::cos(2.*pi*j/4000.))*mmHg;
        const double scale=.9+.1*std::sin(2.*pi*j/4000.);
        const auto next=tube.evaluate(p,scale);
        const double fd=(tube.evaluate(p+.01,scale).area-tube.evaluate(p-.01,scale).area)/.02;
        check(std::abs(fd/next.derivative-1.)<3.e-8,"wall creep derivative");
        tube.commit(rule,next.elasticArea);
    }
    // Equilibrated, the integral of the kernel is log(tau2/tau1).
    z=tube.initialize(85.*mmHg);
    const double ratio=(z.area-a0)/(z.elasticArea-a0);
    check(std::abs(ratio-(1.+.32*std::log(.41/.00081)))<1.e-12,"creep DC gain");
    for (int j=0; j<200; ++j) {
        tube.prepare(rule);
        const auto s=tube.evaluate(85.*mmHg);
        check(std::abs(s.area/z.area-1.)<2.e-14,"creep drift");
        tube.commit(rule,s.elasticArea);
    }
    rejects([] { Wall(.01,.005/mmHg,.15,0.).initialize(0.); });
    rejects([] { Wall(.01,.005/mmHg,-.1,0.); });
    rejects([] { CreepRule bad(0.); });
}

std::pair<double,double> profiles(int n, HistoryOrder order=HistoryOrder::linear) {
    double maxShear=0.,maxFlux=0.;
    for (double alpha : {.5,2.,6.,11.,21.}) {
        Settings s;
        s.dt=.8/n;
        s.history=order;
        const double r=alpha*std::sqrt(s.viscosity*.8/(s.rho*2.*pi));
        const double a=pi*r*r, amp=.4*a;
        FlowHistory history(s,r,amp);
        const auto dc=history.evaluate(amp);
        check(std::abs(dc.momentum*a/(amp*amp)-4./3.)<1.e-13,"steady profile");
        check(std::abs(dc.wallStress*a*r/(amp*s.viscosity)+4.)<2.e-11,"steady shear");
        Complex shear{}, twice{};
        double mean=0.,now=amp;
        const int beats=2+int(std::ceil(alpha*alpha*25./(26.*2.*pi)));
        for (int j=0; j<beats; ++j) for (int i=1; i<=n; ++i) {
            const auto w=std::polar(1.,-2.*pi*i/n);
            const double q=amp*w.real();
            if (j==beats-1) {
                history.prepare(now);
                auto v=history.evaluate(q);
                shear-=2.*v.wallStress*a*r/(amp*s.viscosity*n)*w;
                mean+=v.momentum*a/(amp*amp*n);
                twice+=2.*v.momentum*a/(amp*amp*n)*w*w;
                if (i==n/4) check(v.momentum>0.,"flow reversal variance");
            }
            history.commit(now,q);
            now=q;
        }
        const Complex x(0.,alpha*alpha);
        const auto g=gain(x);
        // For the normalized profile the covariance kernel is
        // 2*(G(x)-G(y))/(x-y). The diagonal uses G's Riccati equation.
        const double dcFlux=.5*(1.+2.*g.imag()/x.imag());
        const Complex f2=.5*(1.+(x+4.*g-g*g)/x);
        maxShear=std::max(maxShear,std::abs(shear/g-1.));
        maxFlux=std::max({maxFlux,std::abs(mean/dcFlux-1.),std::abs(twice/f2-1.)});
    }
    std::cout<<"wall shear "<<maxShear<<", momentum "<<maxFlux<<'\n';
    return {maxShear,maxFlux};
}

void valve() {
    const Heart h;
    bool seen[4]={};
    constexpr double k=1500., dv=150.e-6;
    for (double e : {.08,.3,1.,2.6}) for (double p : {3.,10.,16.,60.,120.,200.}) {
        const double E=e*mmHg*1.e6, root=p*mmHg;
        auto solve=[&](double r) { return ejection(h,E,k,h.deadVolume+dv,r); };
        const auto x=solve(root);
        const auto [v,ps,qo,qi]=x.state;
        seen[2*int(qo>0.)+int(qi>0.)]=true;
        check(std::abs(ps-E*(v-h.deadVolume))<1.e-9,"elastance");
        check(std::abs(k*((v-h.deadVolume)-dv)-qi+qo)<1.e-15,"ventricular mass");
        check(std::abs(qi-std::max(h.fillingPressure-ps,0.)/h.fillingResistance)<1.e-15,
              "filling valve");
        check(qo>0. ? std::abs(root-ps*(1.-h.kappa*qo))<1.e-9 : ps<=root,"aortic valve");
        const double fd=(solve(root-.01).state.ejection-solve(root+.01).state.ejection)/.02;
        check(std::abs(fd-x.conductance)<1.e-15,"valve derivative");
    }
    for (bool x : seen) check(x,"missing valve case");
}

double inventory(const Network& net) {
    const auto u=net.samples();
    const auto x=net.stations();
    double volume=net.chamber() ? net.chamber()->volume : 0.;
    for (const auto& c : net.capacitors()) volume+=c.storage;
    for (size_t i=1; i<x.size(); ++i) if (x[i].vessel==x[i-1].vessel)
        volume+=.5*(u[i-1].area+u[i].area)*(x[i].distance-x[i-1].distance);
    return volume;
}

std::vector<Vessel> loop() {
    return {{"in",0,1,.06,.012,.011,.004/mmHg,.05,4},
            {"L",1,2,.09,.008,.007,.0025/mmHg,.1,6},
            {"R",1,3,.12,.007,.006,.0024/mmHg,.1,8},
            {"bridge",2,3,.03,.002,.002,.0012/mmHg,.23,3,15.*mmHg},
            {"A",2,4,.07,.008,.007,.0023/mmHg,.12,5,0.,Load{4.e7,1.8e8,3.e-9}},
            {"B",3,5,.08,.007,.006,.0022/mmHg,.14,6,0.,Load{6.e7,2.5e8,2.e-9}}};
}

void weights() {
    for (size_t m=4; m<=80; ++m) {
        nodal::Block b(0,m,.01,0.);
        std::vector<double> sum(m+1);
        for (size_t i=0; i<=m; ++i) {
            const auto j=i==0 ? 0 : b.p(i);
            for (size_t k=0; k<=m; ++k) {
                b.flow[k]=1.;
                sum[k]+=nodal::weight(i,m)*b.divergence(i,j);
                b.flow[k]=0.;
            }
        }
        for (size_t i=0; i<=m; ++i)
            check(sum[i]==(i==0 ? -1. : i==m ? 1. : 0.),"nodal volume telescoping");
    }
}

void network(bool total) {
    Settings s;
    if (total) s.junction=Junction::totalHead;
    s.dt=.0005;
    s.venousPressure=s.initialPressure;
    Network rest(s,loop(),0);
    check(rest.nodeCount()==32 && rest.stations().size()==38,"pressure graph dimensions");
    for (int i=0; i<100; ++i) {
        auto a=rest.advanceInflow(0.);
        check(a.iterations==0 && std::abs(a.inventoryRate)<1.e-16,"loop equilibrium");
        for (auto z : rest.samples()) check(z.q==0. && z.p==s.initialPressure,"rest state drift");
    }
    s.venousPressure=0.;
    auto vessels=loop();
    if (total) vessels[3].proximalRadius=.003; // strong reverse-flow expansion
    vessels[4].compression=Compression{.2,.1,1.5,true};
    vessels[5].compression=Compression{.4,.3,2.,false};
    const Heart heart;
    Network net(s,vessels,0,heart);
    double old=inventory(net), now=old, minFlow=0., maxFlow=0., peak=0.;
    for (int j=1; j<=4800; ++j) {
        const double phase=(j%1600)/1600.;
        const double E=mmHg*1.e6*(.08+2.52*std::pow(std::sin(pi*std::min(phase*2.,1.)),2));
        const auto a=net.advanceHeart(E);
        const double next=inventory(net);
        const auto chamber=*net.chamber();
        const auto pressure=[&](size_t i) {
            const auto& state=net.samples()[i];
            const double u=state.q/state.area;
            return state.p+(total ? .5*s.rho*u*u : 0.);
        };
        for (std::array<int,3> ports : {std::array{4,5,12},std::array{11,21,25},std::array{20,24,31}}) {
            for (auto node : ports)
                check(std::abs(pressure(ports[0])-pressure(node))<5.e-8,"junction pressure");
        }
        double out=0.;
        for (auto cap : net.capacitors()) {
            const auto& v=vessels[cap.vessel];
            const auto [e,alpha,beta,follows]=*v.compression;
            const double normalized=E*(1.-heart.kappa*chamber.ejection)/heart.maximumElastance;
            const double storage=v.load->C*(1.-alpha*normalized)*cap.pressure;
            const double flow=cap.pressure/(v.load->R*(follows ? 1.+beta*normalized : 1.));
            check(std::abs(storage-cap.storage)<1.e-17 && std::abs(flow-cap.outflow)<1.e-17,
                  "compression or WK3 volume");
            out+=flow;
        }
        const double residual=((next-now)*1.5-(now-old)*.5)/s.dt+out-chamber.filling;
        peak=std::max(peak,std::abs(residual));
        check(std::abs(next-a.totalVolume)<2.e-17 && a.junction<1.e-15 && a.momentum<2.1e-8 &&
              std::abs(chamber.ejection-net.samples().front().q)<2.e-16,"network inventory");
        check(std::abs(chamber.isovolumicPressure-E*(chamber.volume-heart.deadVolume))<1.e-8,
              "LV pressure");
        maxFlow=std::max(maxFlow,chamber.ejection);
        minFlow=std::min(minFlow,net.samples()[4].q);
        old=now;
        now=next;
    }
    std::cout<<"loop rate "<<peak<<" m3/s, root max "<<maxFlow<<", downstream min "<<minFlow<<'\n';
    check(peak<6.e-15 && maxFlow>1.e-4 && minFlow<0.,"loop reversal or balance");

    rejects([&] { net.advanceInflow(1.e-4); });
    rejects([&] { net.advanceHeart(3.*mmHg*1.e6); });
    rejects([&] { Network bad(s,vessels,0); });
    vessels[5].compression->alpha=1.;
    rejects([&] { Network bad(s,vessels,0,heart); });
    vessels=loop();
    vessels[4].load.reset();
    rejects([&] { Network bad(s,vessels,0); });
    vessels=loop();
    vessels.push_back({"island",8,9,.008,.003,.003,.002/mmHg,.2,2});
    vessels.push_back({"island2",9,8,.008,.003,.003,.002/mmHg,.2,2});
    rejects([&] { Network bad(s,vessels,0); });
}

void rollback() {
    Settings s;
    Network a(s,loop(),0), b(s,loop(),0);
    for (int i=0; i<360; ++i) {
        const double q=9.e-5+5.e-5*std::sin(2.*pi*i/800.);
        if (i==150) {
            const double stored=inventory(a);
            rejects([&] { a.advanceInflow(-1.); }); // valid drive, invalid area at Newton trial
            check(stored==inventory(a),"failed step changed volume");
            rejects([&] { a.advanceHeart(.3*mmHg*1.e6); });
        }
        a.advanceInflow(q);
        b.advanceInflow(q);
        for (size_t j=0; j<a.samples().size(); ++j) {
            const auto x=a.samples()[j], y=b.samples()[j];
            check(x.p==y.p && x.q==y.q && x.area==y.area && x.elasticArea==y.elasticArea &&
                  x.wallStress==y.wallStress && x.momentumFlux==y.momentumFlux,"history rollback");
        }
        check(inventory(a)==inventory(b),"WK3 rollback");
    }
}
} // namespace

int main() {
    wall();
    const auto [s0,f0]=profiles(2048);
    const auto [s1,f1]=profiles(4096);
    const auto [s2,f2]=profiles(8192);
    check(s2<5.e-6 && f2<3.e-8,"harmonic shear or momentum");
    check(s0>2.5*s1 && s1>2.5*s2 && f0>3.8*f1 && f1>3.8*f2,"profile refinement");
    auto [sh,fl]=profiles(256,HistoryOrder::quadratic);
    for (int n : {512,1024,2048,4096}) {
        const auto [shear,flux]=profiles(n,HistoryOrder::quadratic);
        check(sh>5.*shear && fl>7.*flux,"quadratic history refinement");
        sh=shear;
        fl=flux;
    }
    check(sh<1.3e-8 && fl<8.e-11,"quadratic profile accuracy");
    frustum();
    tangents();
    valve();
    weights();
    network(false);
    network(true);
    rollback();
}
