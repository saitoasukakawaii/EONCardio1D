#include "eoncardio1d/Port.hpp"
#include <iostream>
#include <limits>
using namespace eon::cardio1d;
void check(bool ok) { if (!ok) throw std::runtime_error("port check failed"); }
bool close(double a, double b, double tol=1e-9) {
    return std::abs(a-b) <= tol*std::max({1e-12,std::abs(a),std::abs(b)});
}
int main() try {
    check(close(pressureToMmHg(pressureToSI(120.)),120.));
    check(close(flowToMlPerSecond(flowToSI(-42.)),-42.));
    // A high resistance at a tiny outlet gives a pressure error above 1e-8 Pa
    // even for the nearest representable area. Both laws must still close.
    {
        constexpr double area=1.e-8, z=1.e18;
        const auto speed=[](double){return 6.;};
        const auto invariant=[&](double x){return 6*std::log(x/area);};
        const auto pressure=[&](double x){return 10000+1040*36*std::log(x/area);};
        for(auto end:{End::outlet,End::inlet}) {
            const auto r=solveImpedancePort(end,9900.,z,area,0.,1040.,invariant,speed,pressure);
            check(r.outflow>0 && r.dPressureDOutflow<0);
            check(std::abs(r.pressure-9900.-z*r.outflow)<1.1e-8);
            check(std::abs(r.outflow/r.area+invariant(r.area))<3e-14);
        }
    }
    constexpr double rho=1060, a0=3e-5, b=50000, p0=10000;
    const auto c=[](double a){return std::sqrt(b*std::sqrt(a/a0)/(2*rho));};
    const auto I=[&](double a){return 4*(c(a)-c(a0));};
    const auto P=[](double a){return p0+b*(std::sqrt(a/a0)-1);};
    const auto inv=[](double p){return a0*std::pow(1+(p-p0)/b,2);};
    for (auto end : {End::inlet,End::outlet}) {
        for (double q : {-3e-6,0.,3e-6}) {
            const auto flow=[&](double x){return solvePort(end,Control::outflow,x,a0,0,rho,I,c,P,inv);};
            const auto r=flow(q);
            check(close(r.outflow,q));
            check(std::abs(r.outflow/r.area+I(r.area))<1e-10);
            const auto s=solvePort(end,Control::pressure,r.pressure,a0,0,rho,I,c,P,inv);
            check(close(s.area,r.area)); check(close(s.outflow,q));
            const double eps=1e-9;
            check(close((flow(q+eps).pressure-flow(q-eps).pressure)/(2*eps),r.dPressureDOutflow,1e-6));
        }
        const auto r=solvePort(end,Control::outflow,axialSign(end)*2e-6,a0,2e-6,rho,I,c,P,inv);
        check(close(r.area,a0)); check(close(r.pressure,p0));
    }
    // Constant c, logarithmic tube law: Q=-2*c*A0 has a legal
    // subcritical root at A>A0 despite |Q|/A0>c.
    for (auto end : {End::inlet,End::outlet}) {
        constexpr double cstar=2.;
        const auto cs=[](double){return cstar;};
        const auto Is=[](double a){return cstar*std::log(a/a0);};
        const auto Ps=[](double a){return p0+rho*cstar*cstar*std::log(a/a0);};
        const auto invs=[](double p){return a0*std::exp((p-p0)/(rho*cstar*cstar));};
        const double q=-2*cstar*a0;
        const auto r=solvePort(end,Control::outflow,q,a0,0,rho,Is,cs,Ps,invs);
        check(r.area>2*a0 && std::abs(r.outflow/r.area)<cstar);
        check(std::abs(r.outflow/r.area+Is(r.area))<1e-10);
        check(close(solvePort(end,Control::pressure,r.pressure,a0,0,rho,Is,cs,Ps,invs).outflow,q));
        bool infeasible=false;
        try { solvePort(end,Control::outflow,-3*cstar*a0,a0,0,rho,Is,cs,Ps,invs); }
        catch(const std::runtime_error&) { infeasible=true; }
        check(infeasible);
    }
    // For an outgoing pure wave, imposing the resting incoming invariant
    // must leave its face state unchanged (both physical ends).
    for(auto end:{End::inlet,End::outlet}) {
        const double a=1.01*a0,u=I(a);
        auto r=solveAbsorbingPort(end,p0,a,axialSign(end)*a*u,rho,I,c,P,inv,
            [&](double z){return a0*std::pow(1.+z/(4.*c(a0)),4);});
        check(close(r.area,a)&&close(r.outflow,a*u)&&close(r.pressure,P(a)));
    }
    bool rejected=false;
    try { solvePort(End::outlet,Control::pressure,p0-2*b,a0,0,rho,I,c,P,inv); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected); rejected=false;
    try { solvePort(End::inlet,Control::outflow,1.,a0,0,rho,I,c,P,inv); }
    catch (const std::runtime_error&) { rejected=true; }
    check(rejected); rejected=false;
    try { solvePort(End::inlet,Control::outflow,std::numeric_limits<double>::quiet_NaN(),a0,0,rho,I,c,P,inv); }
    catch (const std::invalid_argument&) { rejected=true; }
    check(rejected);
    std::cout << "coupling port checks passed\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
