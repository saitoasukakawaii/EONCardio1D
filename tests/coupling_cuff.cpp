#include <eoncardio1d/CuffLaw.hpp>
#include <iostream>
#include <eoncardio1d/CuffWindow.hpp>

namespace {
void close(double got, double expected, double tol) {
    if (!std::isfinite(got) || std::abs(got - expected) > tol*std::max(1.,std::abs(expected)))
        throw std::runtime_error("cuff characteristic or pressure mismatch");
}
}

int main() try {
    const eon::cardio1d::CuffLaw law{{.04,.02,.85}};
    constexpr double a0 = 4.5e-6, rho = 1060;
    law.wall.validate();
    for (double p : {-100.,-30.,-1.,0.,1.,50.,110.}) {
        const double a = a0*(p <= 0 ? std::exp(.04*p) : 3.-2.*std::exp(-.02*p));
        close(law.area(133.322*p,a0)/a,1.,1e-12);
        close(law.pressure(a,a0),133.322*p,1e-10);
        const double c = law.speed(a,a0,rho);
        const double h = 1e-6*a;
        auto diff = [&](auto f){return (f(a+h)-f(a-h))/(2*h);};
        const double dp = diff([&](double x){return law.pressure(x,a0);});
        close(law.dpda(a,a0),dp,1e-6);
        close(c*c,a*dp/rho,1e-6);
        close(diff([&](double x){return law.phi(x,a0,rho);}),c*c,1e-6);
        close(diff([&](double x){return law.invariant(x,a0,rho);}),c/a,1e-6);
        if (p != 0) close(diff([&](double x){return law.speed(x,a0,rho);}),
                          law.dcda(a,a0,rho),2e-6);
    }
    eon::cuff::Protocol program{1,2,1,3,150,0};
    program.validate();
    close(program.pressure(2,1),75,1e-14);
    close(program.pressure(4,1),150,1e-14);
    close(program.pressure(5,1),100,1e-14);
    close(program.pressure(7,1),0,1e-14);
    // Linear area crossings, including an endpoint exactly on A0.
    eon::cardio1d::CuffWindow::Segment gauge{};
    gauge.area=2.;
    gauge.sample(3.,3.,.5,1.,-10.,0.);
    close(gauge.compressedSeconds,1.,1e-14);
    close(gauge.peakRadialVelocity,(std::sqrt(.5)-std::sqrt(2.))/(3.*std::sqrt(std::acos(-1.))),1e-14);
    gauge.sample(4.,1.,1.,1.,0.,0.);
    gauge.sample(5.,1.,1.,1.,0.,0.);
    gauge.sample(7.,2.,.5,1.,-10.,0.);
    gauge.sample(8.,1.,.5,1.,-10.,0.);
    gauge.sample(9.,1.,2.,1.,10.,2e-6);
    close(gauge.compressedSeconds,5.+1./3.,1e-14);
    close(gauge.peakTime,8.5,1e-14);
    close(gauge.peakRadialVelocity,(std::sqrt(2.)-std::sqrt(.5))/std::sqrt(std::acos(-1.)),1e-14);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
