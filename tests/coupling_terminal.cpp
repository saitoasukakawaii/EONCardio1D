#include "eoncardio1d/TerminalLoad.hpp"
#include <algorithm>
#include <iostream>
using namespace eon::cardio1d;
void near(double a,double b,double tol,const char* msg){if(!std::isfinite(a)||std::abs(a-b)>tol)throw std::runtime_error(msg);}
void energyBalance() {
    // Integrate (Pc-Pout)^2/Rd independently for a held, possibly
    // reversed flow. Pc(t)-Pout = B + D exp(-t/tau).
    for (double rp : {0., 2.e8}) for (double q : {-4.e-6, 0., 7.e-6})
    for (double x : {1.e-12, 1.e-5, .1, 1., 2., 10., 1.e6}) {
        const TerminalLoad l{rp, 1.8e9, 2.e-10, 700.};
        const double dt = x*l.rd*l.compliance, pc = 11000.;
        const auto t = trialLoad(l, pc, q, dt);
        const double b = l.rd*q, d = pc-l.reservoir-b;
        const auto avg = [](double z) { return -std::expm1(-z)/z; };
        const double distal = dt/l.rd*(b*b+2.*b*d*avg(x)+d*d*avg(2.*x));
        const double work = q*(t.pressure-l.reservoir)*dt;
        const double stored = .5*t.storageChange*(pc+t.nextPc-2.*l.reservoir);
        const double dissipated = work-stored;
        const double tol = 1.e-12*(std::abs(work)+std::abs(stored)+std::abs(distal));
        near(dissipated, rp*q*q*dt+distal, tol, "RCR energy balance");
        if (dissipated < -tol) throw std::runtime_error("active passive load");
    }
    // Tiny pressure increments must not be lost to a common offset.
    const TerminalLoad stiff{0., 1.e8, 1.e-15, 9500.};
    const auto release = trialLoad(stiff, 9501., 0., 1.e7);
    near(release.distalVolume, stiff.compliance, 1.e-29, "stiff capacitor release volume");
    const auto feed = trialLoad(stiff, 9500., 1.e-21, 1.e-7);
    near(feed.distalVolume+feed.storageChange, 1.e-28, 1.e-41, "sub-ulp volume transfer");
}
int main()try{
    energyBalance();
    const TerminalLoad load{2e8,1.8e9,2e-10,700.};
    for(double dt:{1e-12,1e-6,.001,.1,1.,10.})for(double q:{-4e-6,0.,7e-6}){
        const double pc=11000.;const auto r=trialLoad(load,pc,q,dt);
        const long double x=static_cast<long double>(dt)/(static_cast<long double>(load.rd)*load.compliance);
        const long double end=pc-std::expm1(-x)*(load.reservoir+load.rd*static_cast<long double>(q)-pc);
        near(r.nextPc,double(end),1e-9,"exact capacitor endpoint");
        near(r.storageChange+r.distalVolume,dt*q,1e-19+1e-12*std::abs(dt*q),"integrated mass");
        const double dq=1e-8;
        near((trialLoad(load,pc,q+dq,dt).pressure-trialLoad(load,pc,q-dq,dt).pressure)/(2*dq),r.dPressureDFlow,1.,"analytic tangent");
        const auto half=trialLoad(load,pc,q,dt/2), other=trialLoad(load,half.nextPc,q,dt/2);
        near(other.nextPc,r.nextPc,1e-9,"substep endpoint");
        near(.5*(half.pressure+other.pressure),r.pressure,1e-9,"integrated pressure substeps");
    }
    const auto r=trialLoad({0,2e9,0,100},100,-1e-6,.02);
    near(r.pressure,-1900,1e-12,"resistor backflow");near(r.distalVolume,-2e-8,1e-20,"resistor volume");
    bool rejected=false;try{trialLoad({1,2,-1,0},0,0,1);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)throw std::runtime_error("bad compliance accepted");
    std::cout<<"terminal load exact integration checks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
