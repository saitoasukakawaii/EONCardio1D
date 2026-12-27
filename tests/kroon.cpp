#include "eoncardio1d/Kroon.hpp"
#include "eoncardio1d/KroonMomentum.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace eon::cardio1d::kroon;
namespace {
using Complex=std::complex<double>;
constexpr double pi=std::numbers::pi;
void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template<class F> void rejects(F call) {
    try { call(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("Kroon invalid data accepted");
}

void constitutive() {
    Parameters m;
    const double r=.003, h=.0003, e=700000.;
    Section wall(m,r,h,e);
    check(wall.evaluate(m.p0).area==wall.referenceArea(),"wrong area anchor");
    const double ca=2.*pi*(1.-m.poisson*m.poisson)*std::pow(r,3)/(h*e);
    // Midpoint quadrature of C_A independent of the analytic primitive.
    for (double p : {0.,2700.,10000.,32000.}) {
        const int n=200000;
        const double dp=(p-m.p0)/n;
        double a=pi*r*r;
        for (int j=0; j<n; ++j) {
            const double x=(m.p0+(j+.5)*dp-2700.)/4000.;
            a+=dp*ca*(.4+5./(1.+x*x));
        }
        const auto g=wall.evaluate(p);
        check(std::abs(a-g.area)<4e-10*a,"nonlinear area integral");
        const double fd=(wall.evaluate(p+.01).area-wall.evaluate(p-.01).area)/.02;
        check(std::abs(fd-g.compliance)<2e-8*g.compliance,"area derivative");
    }
    Section small(m,.0005,h,e);
    check(small.boundaryFraction()==1. && small.momentumFactor()==2.,"zeta=0 limit");
    const double a=small.referenceArea(),q=1e-7;
    check(std::abs(small.shear(a,q,0.)+2.*m.viscosity*q/(.0005*a))<1e-13,"small-vessel shear");
    m.viscosity=1.e-25;
    Section plug(m,r,h,e);
    check(std::abs(plug.momentumFactor()-1.-plug.boundaryFraction()/3.)<1e-14,"plug limit");
    rejects([&]{ Section(m,.00999,.00087,4.e5).evaluate(0.); });
    rejects([&]{ wall.evaluate(std::numeric_limits<double>::infinity()); });
    rejects([&]{ wall.shear(a,q,std::numeric_limits<double>::quiet_NaN()); });
    m.poisson=1.;
    rejects([&]{ Section invalid(m,r,h,e); });
}

void derivatives() {
    Parameters m;
    double worst=0.;
    for (int i=0; i<48; ++i) {
        const double rl=.0008+.00013*i, rr=rl*(1.+.2*std::sin(i));
        Section l(m,rl,rl*.18,5.e5), r(m,rr,rr*.16,4.e5);
        const double k0=250.+70.*i;
        const double pl=12000.+3000.*std::cos(i), pr=pl-1800.*std::sin(i);
        const double ql=l.referenceArea()*.9*std::cos(2*i);
        const double qr=r.referenceArea()*.6*std::sin(4*i);
        const auto row=[&](double dl, double dr, double dq, double du) {
            return detail::momentumRow(m,.012,k0,(pr+dr)-(pl+dl),
                {l,l.evaluate(pl+dl),ql+dq,ql*13.+k0*dq},
                {r,r.evaluate(pr+dr),qr+du,qr*27.+k0*du});
        };
        const auto a=row(0.,0.,0.,0.);
        for (int j=0; j<4; ++j) {
            const double h=j<2 ? 2. : 1e-3*rl*rl;
            const auto f=[&](double s) {
                return row(j==0?s:0.,j==1?s:0.,j==2?s:0.,j==3?s:0.).residual;
            };
            const double fd=(8.*(f(h)-f(-h))-(f(2.*h)-f(-2.*h)))/(12.*h);
            const double jac=j==0 ? a.pL : j==1 ? a.pR : j==2 ? a.qL : a.qR;
            const double error=std::abs(fd-jac)/std::max(1.,std::abs(jac));
            check(std::isfinite(error) && error<2e-9,"implicit momentum derivative");
            worst=std::max(worst,error);
        }
    }
    std::cout<<"192 momentum derivatives, max scaled error "<<worst<<'\n';
}

void retry(Mass mass, Momentum momentum=Momentum::lagged) {
    Settings s;
    s.venousPressure=s.initialPressure;
    s.mass=mass;
    s.momentum=momentum;
    std::vector<Vessel> v{
        {"trunk",3,11,.09,.006,.005,.0006,4.e5,4,{}},
        {"a",11,20,.08,.003,.0029,.0004,5.e5,2,{}},
        {"b",11,57,.07,.0031,.0028,.0004,5.e5,2,{}},
        {"bridge",20,57,.01,.0009,.0009,.0002,8.e5,1,{}},
        {"l",20,34,.05,.0027,.002,.0003,5.e5,3,Load{1.e9,1.6e9,1.e-10}},
        {"r",57,84,.04,.0025,.002,.0003,5.e5,3,Load{1.e9,1.9e9,1.2e-10}}
    };
    Network subject(s,v,3), control(s,v,3);
    check(subject.nodeCount()==15 && subject.samples().size()==21,"bad loop layout");
    for (int i=0; i<30; ++i) {
        const double q=i<3 ? 0. : 2.e-6*std::sin((i-3)*.2);
        const auto a=subject.advance(q);
        control.advance(q);
        check(a.junction<3.e-19 && a.load<3.e-18 && a.mass<3.e-16 &&
              a.momentum<1.e-10, "discrete residual");
        if (mass==Mass::area) check(std::abs(a.inventoryRate)<5.e-16,"area inventory");
        rejects([&]{subject.advance(-1.);});
        rejects([&]{subject.advance(std::numeric_limits<double>::quiet_NaN());});
        for (size_t j=0; j<control.samples().size(); ++j) {
            auto x=subject.samples()[j],y=control.samples()[j];
            check(x.p==y.p && x.q==y.q && x.area==y.area,"retry altered accepted state");
            if (i<3) check(x.p==s.initialPressure && x.q==0.,"equilibrium drift");
        }
        for (size_t j=0; j<control.capacitors().size(); ++j)
            check(subject.capacitors()[j].pressure==control.capacitors()[j].pressure,
                  "retry altered WK3 state");
    }
    v[4].load.reset();
    rejects([&]{Network bad(s,v,3);});
    v[4].load=v[5].load;
    v[4].start=99;
    v[4].end=99;
    rejects([&]{Network bad(s,v,3);});
}

// Small-signal transfer impedance at angular frequency w. With the published
// lagged right hand side, friction and gradient shear each acquire one sample
// of delay. Trapezoidal spatial integration gives a Cayley transfer per cell.
constexpr double r=.003,h=.00035,e=4.e5,length=.12,T=.25,amplitude=5.e-9;
constexpr Load load{1.5e8,2.e8,1.e-10};
struct Transfer { Complex inlet, distal, flow; };

Transfer transfer(int n, int steps, Momentum momentum) {
    const Complex iw(0.,2.*pi/T);
    const Complex lag=steps ? std::exp(-iw*T/double(steps)) : Complex(1.);
    const Complex d=steps ? (3.-4.*lag+lag*lag)*double(steps)/(2.*T) : iw;
    const Complex delay=momentum==Momentum::implicit ? Complex(1.) : lag;
    const double a=pi*r*r, rho=1050., mu=.0045;
    const double layer=std::sqrt(T*mu/(a*rho)), x=1.-(1.-layer)*(1.-layer);
    const double c=1.5*pi*r*r*r/(h*e)*(.4+5./(1.+2.65*2.65));
    const Complex series=(rho*d/a+4.*pi*mu*delay/(x*a*a))/(1.-.5*x*delay);
    const Complex gamma=std::sqrt(series*c*d), zc=series/gamma;
    const Complex argument=n ? 2.*n*std::atanh(gamma*length/(2.*n)) : gamma*length;
    const Complex z=load.Z+1./(1./load.R+d*load.C);
    const Complex f=1./(std::cosh(argument)+z/zc*std::sinh(argument));
    return {f*(z*std::cosh(argument)+zc*std::sinh(argument)),f*z,f};
}

double harmonic(int n, int steps, Mass mode, Momentum momentum=Momentum::lagged) {
    Settings s;
    s.material.period=T;
    s.dt=T/steps;
    s.mass=mode;
    s.momentum=momentum;
    s.venousPressure=s.initialPressure;
    Network tube(s,{{"tube",0,1,length,r,r,h,e,static_cast<size_t>(n),load}},0);
    Transfer result{};
    for (int cycle=0; cycle<30; ++cycle) {
        for (int j=1; j<=steps; ++j) {
            const double phase=2.*pi*j/steps;
            tube.advance(amplitude*std::cos(phase));
            if (cycle==29) {
                const auto a=tube.samples().front(), b=tube.samples().back();
                const Complex weight=std::polar(2./(steps*amplitude),-phase);
                result.inlet+=weight*(a.p-s.initialPressure);
                result.distal+=weight*(b.p-s.initialPressure);
                result.flow+=weight*b.q;
            }
        }
    }
    auto error=[&](Transfer ref) {
        return std::max({std::abs(result.inlet/ref.inlet-1.),
                         std::abs(result.distal/ref.distal-1.),
                         std::abs(result.flow/ref.flow-1.)});
    };
    const double discrete=error(transfer(n,steps,momentum));
    const double continuous=error(transfer(0,0,momentum));
    std::cout<<"cells "<<n<<" steps "<<steps<<" harmonic error "<<discrete
             <<" continuous "<<continuous<<'\n';
    check(discrete<2e-7,"complex harmonic transfer");
    return continuous;
}
} // namespace

int main() try {
    constitutive();
    derivatives();
    for (auto mode : {Mass::pressure,Mass::area}) {
        retry(mode);
        const double a=harmonic(12,64,mode), b=harmonic(24,128,mode), c=harmonic(48,256,mode);
        check(b<.65*a && c<.65*b && c<.01,"harmonic refinement");
    }
    retry(Mass::area,Momentum::implicit);
    const auto test=[](int n,int steps) { return harmonic(n,steps,Mass::area,Momentum::implicit); };
    const double a=test(12,64), b=test(24,128), c=test(48,256);
    check(b<.30*a && c<.30*b && c<.001,"implicit harmonic order");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
