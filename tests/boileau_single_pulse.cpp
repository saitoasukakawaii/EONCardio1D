#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
using namespace eon::cardio1d;
// Boileau et al. 2015, DOI 10.1002/cnm.2732, section 4.1, Table II, Eq.14.
// Use the nonlinear production solver, with no fitted phase or amplitude.
constexpr double rho=1050., radius=.01,L=10.,E=400000.,thickness=.0015,nu=.5;
constexpr double A0=std::numbers::pi*radius*radius,beta=E*thickness/((1.-nu*nu)*radius);
const double c0=std::sqrt(beta/(2*rho)),Z=rho*c0/A0;
double inflow(double t){return 1e-6*std::exp(-10000.*(t-.05)*(t-.05));}
int main(int argc,char** argv)try {
    if(argc<4)throw std::invalid_argument("usage: boileau-single-pulse cells viscosity output.csv [legacy|mc|characteristic_csl] [--courant C] [--mean] [--reverse]");
    const int M=std::stoi(argv[1]);const double mu=std::stod(argv[2]);
    const std::string reconstruction=argc>=5?argv[4]:"legacy";
    bool mean=false,reverse=false,customStep=false;
    double fraction=.8;
    for(int j=5;j<argc;++j) {
        const std::string option=argv[j];
        if(option=="--mean" && !mean)mean=true;
        else if(option=="--reverse" && !reverse)reverse=true;
        else if(option=="--courant" && !customStep && j+1<argc) {
            const std::string value=argv[++j];
            std::size_t used=0;
            fraction=std::stod(value,&used);
            if(used!=value.size() || !(fraction>0. && fraction<1.))
                throw std::invalid_argument("courant must be in (0,1)");
            customStep=true;
        } else throw std::invalid_argument("invalid or duplicate pulse option");
    }
    if(M<100||M>100000||!(mu==0.||mu==.004))throw std::invalid_argument("invalid resolution/viscosity");
    auto cfg=YAML::Load(R"(
blood: {rho: 1050, mu: 0, sigma: 0.5}
solver: {Period: 2, Ccfl: 0.8}
network:
  - {label: single-pulse, sn: 1, tn: 2, L: 10, M: 1000, R0: 0.01, E: 400000, h0: 0.0015, Pd: 0, Pext: 0, gamma_profile: 9, inlet: external, outletType: external}
)");
    cfg["blood"]["mu"]=mu;cfg["network"][0]["M"]=M;
    cfg["network"][0]["reconstruction"]=reconstruction;
    // Retain .8 * maxDt(Ccfl=.8) for the registered comparison. With an
    // explicit Courant number reserve the remaining slack for boundary waves.
    if(customStep)cfg["solver"]["Ccfl"]=1.;
    CoupledNetwork net(cfg);const double initial=net.volume(),dx=L/M;
    std::ofstream out(argv[3]);if(!out)throw std::runtime_error("cannot open output");
    out<<std::setprecision(17)<<"t,x,area_m2,flow_m3_s,pressure_pa\n";
    double transfer=0.,maxBalance=0.,maxDrift=0.,maxInwardInvariant=0.;std::size_t steps=0;
    for(double target:{.1,.3,.5,.7,.9,1.1,1.3,1.5,1.8}) {
        while(net.time()<target) {
            const double h=std::min(fraction*net.maxDt(),target-net.time());
            if(net.time()+h<=net.time())throw std::runtime_error("unrepresentable time");
            const double t=net.time();
            const double q=mean ? .5e-8*std::sqrt(std::numbers::pi)*
                (std::erf(100.*(t+h-.05))-std::erf(100.*(t-.05)))/h : inflow(t+.5*h);
            const std::array cmd{PortCommand{reverse?2u:1u,Control::outflow,-q},
                                 PortCommand{reverse?1u:2u,Control::absorbing,0.}};
            const auto r=net.trialStep(h,cmd);transfer+=r.outwardVolume;
            maxBalance=std::max(maxBalance,std::abs(r.volumeResidual));
            maxDrift=std::max(maxDrift,std::abs(r.volumeAfter-initial+transfer));
            const auto& f=r.ports[reverse?0:1].fluxState;
            maxInwardInvariant=std::max(maxInwardInvariant,std::abs(f.outflow/f.area-4*(f.waveSpeed-c0)));
            net.commit();++steps;
        }
        const auto v=net.committedFields().at(0);
        for(int j=0;j<M;++j)out<<net.time()<<','<<(j+.5)*dx<<','<<v.area[j]<<','<<v.flow[j]<<','<<beta*(std::sqrt(v.area[j]/A0)-1.)<<'\n';
    }
    out.close();if(!out)throw std::runtime_error("output write failed");
    if(maxBalance>1e-15||maxDrift>1e-14||maxInwardInvariant>1e-9)throw std::runtime_error("pulse mass/absorbing characteristic failed");
    std::cout<<std::setprecision(16)<<"M="<<M<<" mu="<<mu<<" c0="<<c0
             <<" reconstruction="<<reconstruction<<" courant="<<(customStep?fraction:.64)
             <<" inflow="<<(mean?"mean":"midpoint")<<" direction="<<(reverse?"reverse":"forward")
             <<" steps="<<steps<<" max_balance_m3="<<maxBalance<<" cumulative_mass_m3="<<maxDrift<<" incoming_invariant_m_s="<<maxInwardInvariant<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
