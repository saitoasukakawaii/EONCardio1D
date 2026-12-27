#include "eoncardio1d/LoadedNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <array>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <limits>
using namespace eon::cardio1d;
namespace {
void check(bool yes,const char* message){if(!yes)throw std::runtime_error(message);}
void close(double a,double b,double tol,const char* message){check(std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol,message);}
void local(){
    constexpr double A0=3e-5,rho=1060.,c=2.,p0=1000.;
    auto invariant=[](double a){return c*std::log(a/A0);};
    auto speed=[](double){return c;};
    auto pressure=[](double a){return p0+rho*c*c*std::log(a/A0);};
    auto inverse=[](double p){return A0*std::exp((p-p0)/(rho*c*c));};
    for(auto end:{End::inlet,End::outlet})for(double z:{0.,1e7,2e9,1e12})for(double q:{-3e-6,0.,2e-6}){
        // Manufacture an admissible root from the independent logarithmic law.
        const auto reference=solvePort(end,Control::outflow,q,A0,0.,rho,invariant,speed,pressure,inverse);
        const double intercept=reference.pressure-z*q;
        const auto result=solveImpedancePort(end,intercept,z,A0,0.,rho,invariant,speed,pressure);
        close(result.outflow,q,1e-14,"direct impedance flow");
        close(result.area,reference.area,1e-14,"direct impedance area");
        close(result.pressure,intercept+z*result.outflow,1e-6,"affine pressure equation");
        close(result.outflow/result.area+invariant(result.area),0.,1e-12,"outgoing invariant");
    }
    // With frozen radial velocity variance the characteristic eigenvalue
    // changes, but dp/d(log A) is determined solely by the tube stiffness.
    constexpr double variance=5.,effective=3.;
    auto shifted=[](double a){return effective*std::log(a/A0);};
    for(auto end:{End::inlet,End::outlet})for(double ratio:{.85,1.12}) {
        const double a=A0*ratio, axial=4.e-6;
        const double u=axialSign(end)*axial/A0-effective*std::log(ratio);
        const double q=a*u, p=pressure(a), tangent=-rho*c*c/(a*(effective-u));
        const auto solve=[&](double x){
            return solvePort(end,Control::outflow,x,A0,axial,rho,shifted,speed,pressure,inverse,variance);
        };
        const double dq=1.e-10;
        const double fd=(solve(q+dq).pressure-solve(q-dq).pressure)/(2.*dq);
        close(fd,tangent,2.e-8*std::abs(tangent),"variance pressure finite difference");
        for(const auto& r:{solve(q),solvePort(end,Control::pressure,p,A0,axial,rho,shifted,
                                               speed,pressure,inverse,variance),
                           solveImpedancePort(end,p-1.e9*q,1.e9,A0,axial,rho,shifted,speed,
                                              pressure,variance)}) {
            close(r.waveSpeed,effective,1.e-14,"variance characteristic speed");
            close(r.area,a,1.e-15,"variance area");
            close(r.outflow,q,1.e-15,"variance flow");
            close(r.pressure,p,1.e-7,"variance wall pressure");
            close(r.dPressureDOutflow,tangent,1.e-10*std::abs(tangent),"variance tangent");
        }
    }
    bool bad=false;try{solveImpedancePort(End::outlet,p0,-1.,A0,0.,rho,invariant,speed,pressure);}
    catch(const std::invalid_argument&){bad=true;}check(bad,"negative impedance accepted");
    bad=false;try{solveImpedancePort(End::outlet,1e9,0.,A0,0.,rho,invariant,speed,pressure);}
    catch(const std::runtime_error&){bad=true;}check(bad,"unreachable subcritical pressure accepted");
}
YAML::Node config(bool vein,bool parallel){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network:
  - {label: root, sn: 1, tn: 2, L: 0.08, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: left, sn: 2, tn: 3, L: 0.1, M: 25, R0: 0.0025, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
  - {label: right, sn: 2, tn: 4, L: 0.09, M: 22, R0: 0.002, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    cfg["solver"]["couplingParallel"]=parallel;
    if(vein)for(auto v:cfg["network"]){v["vesselType"]="vein";v["Pd"]=0.;v["Pext"]=66.661;v["Pinit"]=60.;}
    return cfg;
}
void native(bool vein,bool parallel){
    auto cfg=config(vein,parallel);CoupledNetwork old(cfg),direct(cfg);
    const double p=vein?60.:10000.;
    const double bias=vein?.02:50.;
    // Opposite load offsets force real bidirectional terminal exchange from rest.
    std::vector<Outlet> a{{{0.,1.2e9,0.,p+bias},p+bias,0.},{{2e8,1e9,2e-10,p-bias},p-bias,0.}},b=a;
    const double initialPc=b[1].pc;
    const double h=.2*old.maxDt(),initial=direct.volume();
    long double supplied=0.,distal=0.;
    std::size_t oldTrials=0,newTrials=0;double pError=0.,qError=0.,areaError=0.,maxMass=0.;bool reverse=false,forward=false;
    for(int i=0;i<160;++i){
        const double q=(vein?1e-10:1e-6)*std::sin(.08*i);
        const auto x=advanceLoadedNetwork(old,a,h,q),y=advanceLoadedNetworkDirect(direct,b,h,q);
        oldTrials+=x.networkTrials;newTrials+=y.networkTrials;
        check(y.networkTrials==1&&direct.time()==old.time(),"single network advance and time");
        for(std::size_t k=0;k<b.size();++k){
            pError=std::max(pError,std::abs(x.loads[k].pressure-y.loads[k].pressure));
            qError=std::max(qError,std::abs(x.flows[k]-y.flows[k]));
            forward|=y.flows[k]>0.;reverse|=y.flows[k]<0.;
            distal+=y.loads[k].distalVolume;
        }
        supplied+=h*q;
        const auto f=old.committedFields(),g=direct.committedFields();
        for(std::size_t j=0;j<f.size();++j)for(std::size_t k=0;k<f[j].area.size();++k)
            areaError=std::max(areaError,std::abs(f[j].area[k]-g[j].area[k])/g[j].area[k]);
        const long double storage=b[1].law.compliance*(b[1].pc-initialPc);
        maxMass=std::max(maxMass,double(std::abs(direct.volume()-initial+storage-supplied+distal)));
    }
    check(oldTrials>newTrials&&newTrials==160,"full network trial count");
    check(pError<2e-4&&qError<1e-12&&areaError<1e-7&&maxMass<1e-14,"native direct/reference agreement");
    check(reverse&&forward,"both flow signs were not exercised");
    const auto before=direct.checkpointCommitted();const auto saved=b;
    // Force a port solve failure after the inlet state has been reconstructed.
    b[1].pc=1e12;bool bad=false;
    try{advanceLoadedNetworkDirect(direct,b,h,0.);}catch(const std::runtime_error&){bad=true;}
    check(bad&&!direct.hasTrial()&&direct.checkpointCommitted()==before&&b[0].pc==saved[0].pc&&b[1].pc==1e12,"transaction failure changed state");
    // Affine coefficient is single-step only; reject a stale RCR response in a macro window.
    std::vector<PortCommand> commands;for(auto port:direct.ports())commands.push_back({port.node,Control::impedance,p,1e9});
    bad=false;try{direct.trialWindow(h,commands);}catch(const std::invalid_argument&){bad=true;}
    check(bad&&!direct.hasTrial()&&direct.checkpointCommitted()==before,"impedance macro-window accepted");
    std::cout<<std::setprecision(12)<<(vein?"vein":"artery")<<" direct/reference PASS: full_trials="<<oldTrials<<'/'<<newTrials
             <<" max_pressure_difference_pa="<<pError<<" max_flow_difference_m3_s="<<qError
             <<" max_relative_area_difference="<<areaError<<" max_mass_error_m3="<<maxMass<<'\n';
}
}
int main(int argc,char** argv)try{
    bool parallel=argc==2&&std::string(argv[1])=="--parallel";
    if(argc>1&&!parallel)throw std::invalid_argument("usage: coupling-impedance-check [--parallel]");
#ifndef _OPENMP
    if(parallel)throw std::invalid_argument("requires OpenMP");
#endif
    local();native(false,parallel);native(true,parallel);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
