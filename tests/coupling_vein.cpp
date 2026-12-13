#include "eoncardio1d/Port.hpp"
#include "VeinLaw.h"
#include <iostream>
using namespace eon::cardio1d;
void check(bool ok) { if (!ok) throw std::runtime_error("venous port check failed"); }
int main() try {
    constexpr double rho=1050, a0=3e-5, k=33.3333, pext=66.661;
    const auto c=[](double a){return vein::speed(a,a0,k,rho);};
    const auto I=[](double a){return vein::invariant(a,a0,k,rho);};
    const auto P=[](double a){return pext+vein::pressure(a,a0,k);};
    const auto inv=[](double p){return a0*vein::ratioFromPressure((p-pext)/k);};
    for (auto end : {End::inlet, End::outlet}) {
        for (double ratio : {0.25,0.65,1.,1.2}) {
            const double a=ratio*a0;
            const double q0=0.05*a*c(a);
            for (double q : {-q0,0.,q0}) {
                const auto r=solvePort(end,Control::outflow,q,a,0,rho,I,c,P,inv);
                const auto s=solvePort(end,Control::pressure,r.pressure,a,0,rho,I,c,P,inv);
                check(std::abs(r.outflow/r.area+I(r.area)-I(a)) < 1e-10*std::max(1.,std::abs(I(a))));
                check(std::abs(s.area-r.area)<1e-11*r.area);
                check(std::abs(s.outflow-q)<1e-10*a*c(a));
                const double eps=1e-5*q0;
                const auto l=solvePort(end,Control::outflow,q-eps,a,0,rho,I,c,P,inv);
                const auto h=solvePort(end,Control::outflow,q+eps,a,0,rho,I,c,P,inv);
                check(std::abs((h.pressure-l.pressure)/(2*eps)-r.dPressureDOutflow)<2e-5*std::abs(r.dPressureDOutflow));
                check(r.area>0 && std::abs(r.outflow/r.area)<r.waveSpeed);
            }
        }
    }
    std::cout << "venous coupling port checks passed\n";
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
