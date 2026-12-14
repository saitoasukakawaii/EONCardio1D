#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/JunctionTangent.hpp"
#include <yaml-cpp/yaml.h>
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void near(double a,double b,double scale,double tol,double& worst){
    const double e=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(e)||e>tol){std::cerr<<"actual="<<a<<" expected="<<b<<" scaled="<<e<<'\n';throw std::runtime_error("JVP difference");}
    worst=std::max(worst,e);
}
YAML::Node config(bool chain,bool venous){
    auto c=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}
network:
  - {label: up, sn: 1, tn: 2, L: 0.04, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., inlet: external, outletType: external, reconstruction: mc}
)");
    if(chain){
        c["network"][0].remove("outletType");
        c["network"].push_back(YAML::Load("{label: down, sn: 2, tn: 3, L: 0.06, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., outletType: external, reconstruction: mc}"));
    }
    if(venous)for(std::size_t k=0;k<c["network"].size();++k){
        auto v=c["network"][k];v["vesselType"]="vein";v.remove("E");v["K"]=40.;
    }
    return c;
}
void run(bool chain,bool vein,int mode,double& worst){
    CoupledNetwork n(config(chain,vein));auto e=n.makeCellResidualEvaluator();
    const auto snapshot=n.checkpointCommitted();const auto& layout=e->layout();
    auto x=n.committedCellState(),d=x;
    const std::array<double,5> profile{.01,.021,.034,.049,.067};
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);
        d[b.areaOffset+j]=.005*x[b.areaOffset+j]*(1.+.17*j);d[b.flowOffset+j]=1e-9*(1.-.11*j);
    }
    const double p=vein?5.:200.;
    std::array cmd{PortCommand{chain?3u:2u,mode==0?Control::pressure:mode==1?Control::impedance:Control::absorbing,p,mode==1?1e8:0.},
                   PortCommand{1,Control::outflow,-2e-8}};
    const std::array dc{CellPortCommandDirection{.01*p,mode==1?2e6:0.},CellPortCommandDirection{3e-10,0.}};
    const auto t=e->evaluateDirection(x,cmd,d,dc);
    require(t.smooth,"fixture must be in a smooth active branch");
    auto evaluate=[&](double h){
        auto y=x;auto c=cmd;
        for(std::size_t j=0;j<x.size();++j)y[j]+=h*d[j];
        for(std::size_t j=0;j<c.size();++j){c[j].value+=h*dc[j].dValue;c[j].impedance+=h*dc[j].dImpedance;}
        return e->evaluate(y,c);
    };
    constexpr double h=1e-3;
    const auto p1=evaluate(h),m1=evaluate(-h),p2=evaluate(h/2),m2=evaluate(-h/2);
    const auto fd=[&](double a,double b,double c,double d){return (4*(c-d)/h-(a-b)/(2*h))/3.;};
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j){
        const double a=x[b.areaOffset+j],c=vein?.8:6.;
        for(auto k:{b.areaOffset+j,b.flowOffset+j}){
            const double scale=a*c*(k==b.areaOffset+j?1.:c)/b.dx;
            near(t.rhsDirection[k],fd(p1.rhs[k],m1.rhs[k],p2.rhs[k],m2.rhs[k]),scale,3e-6,worst);
        }
    }
    for(std::size_t j=0;j<t.ports.size();++j){
        near(t.ports[j].dOutflow,fd(p1.ports[j].outflow,m1.ports[j].outflow,p2.ports[j].outflow,m2.ports[j].outflow),1e-5,3e-6,worst);
        near(t.ports[j].dPressure,fd(p1.ports[j].pressure,m1.ports[j].pressure,p2.ports[j].pressure,m2.ports[j].pressure),vein?100.:10000.,3e-6,worst);
    }
    const auto be=backwardEulerCellDirection(layout,d,t.rhsDirection,.01);
    for(std::size_t j=0;j<be.size();++j)require(be[j]==d[j]-.01*t.rhsDirection[j],"BE direction algebra");
    require(std::abs(t.massDirection.defect)<1e-15,"direction mass balance");
    require(n.checkpointCommitted()==snapshot&&!n.hasTrial(),"JVP mutated accepted network");
}
}
int main()try{
    double worst=0.;int cases=0;
    for(bool chain:{false,true})for(bool vein:{false,true})for(int mode:{0,1,2}){run(chain,vein,mode,worst);++cases;}
    std::cout<<std::setprecision(12)<<"native network JVP cases="<<cases<<" max_scaled_direction_error="<<worst<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
