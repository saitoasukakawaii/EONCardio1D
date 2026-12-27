#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void reject(F f){bool ok=false;try{f();}catch(const std::exception&){ok=true;}require(ok,"invalid base accepted");}
void near(double a,double b,double scale,double& worst){
    const double err=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(err)||err>2e-9)throw std::runtime_error("local pressure column disagrees with native full JVP");
    worst=std::max(worst,err);
}
YAML::Node config(bool venous,bool legacy,bool balanced){
    auto c=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}
network:
  - {label: up, sn: 1, tn: 2, L: 0.04, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., inlet: external, outletType: external}
)");
    auto v=c["network"][0];v["reconstruction"]=legacy?"legacy":"mc";
    if(venous){v["vesselType"]="vein";v.remove("E");v["K"]=40.;}
    else if(balanced)v["wellBalancedArtery"]=true;
    return c;
}
void run(bool venous,bool legacy,bool balanced,double& worst,bool csl=false){
    auto cfg=config(venous,legacy,balanced);
    if(csl)for(auto v:cfg["network"])v["reconstruction"]="characteristic_csl";
    CoupledNetwork n(cfg);auto e=n.makeCellResidualEvaluator();
    const auto checkpoint=n.checkpointCommitted();const auto& layout=e->layout();
    const auto& b=layout.blocks().front();auto x=n.committedCellState();
    const auto profile=csl?std::array{.01,.034,.04,.047,.076}:std::array{.01,.021,.039,.052,.076};
    for(std::size_t j=0;j<b.cells;++j){x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);}
    const double p=venous?5.:200.;
    // Caller command order deliberately differs from native ports() order.
    const std::array commands{PortCommand{2,Control::pressure,p},PortCommand{1,Control::pressure,p*.7}};
    const auto columns=e->pressurePortColumns(x,commands);require(columns.size()==2,"local column shape");
    if(csl)for(const auto& port:columns) {
        bool third=false;
        for(const auto& entry:port.cells)third|=entry.column==b.areaOffset+2||entry.column==b.flowOffset+2;
        require(third,"missing third-cell contribution at the port");
    }
    require(e->directionalBaseStats().builds==1,"expected one native base build");
    for(int k=0;k<4;++k){
        Vector direction(x.size());
        for(std::size_t j=0;j<b.cells;++j){
            direction[b.areaOffset+j]=1e-7*std::sin(.5*j+k+.2);
            direction[b.flowOffset+j]=1e-8*std::cos(.3*j+k+.4);
        }
        const std::array dc{CellPortCommandDirection{.01*p*(k+1),0.},CellPortCommandDirection{-.03*p,0.}};
        const auto full=e->evaluateDirection(x,commands,direction,dc);
        const auto pressureOnly=e->evaluateDirection(x,commands,Vector(x.size(),0.),dc);
        require(full.smooth&&pressureOnly.smooth,"native fixture must be smooth");
        Vector rhs(x.size(),0.);
        for(std::size_t j=0;j<columns.size();++j){
            const auto& c=columns[j];const auto id=e->ports()[j].node;
            const double dp=id==2?dc[0].dValue:dc[1].dValue;
            rhs[c.areaRow]+=dp*c.dRhsArea;rhs[c.flowRow]+=dp*c.dRhsFlow;
            double q=dp*c.dOutflow;for(const auto& t:c.cells)q+=t.dOutflow*direction[t.column];
            near(q,full.ports[j].dOutflow,1e-7,worst);
        }
        for(std::size_t j=0;j<rhs.size();++j)near(rhs[j],pressureOnly.rhsDirection[j],1e-5,worst);
    }
    auto stats=e->directionalBaseStats();require(stats.builds==1&&stats.hits==8,"repeated native base reuse");
    (void)e->evaluate(x,commands);
    const auto rebuilt=e->pressurePortColumns(x,commands);
    require(e->directionalBaseStats().builds==2,"public primal must invalidate");
    for(std::size_t j=0;j<columns.size();++j)near(columns[j].dOutflow,rebuilt[j].dOutflow,1e-10,worst);
    auto invalid=commands;invalid[1]=invalid[0];
    reject([&]{(void)e->evaluate(x,invalid);});
    (void)e->pressurePortColumns(x,commands);require(e->directionalBaseStats().builds==3,"failed primal recovery");
    auto changed=x;changed[0]=std::nextafter(changed[0],2*changed[0]);
    (void)e->pressurePortColumns(changed,commands);require(e->directionalBaseStats().builds==4,"changed state cache miss");
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"native cache changed source network");
}
}
int main()try{
    double worst=0.;int cases=0;
    for(bool legacy:{false,true})for(int mode:{0,1,2}){run(mode==2,legacy,mode==1,worst);++cases;}
    for(bool balanced:{false,true}){run(false,false,balanced,worst,true);++cases;}
    run(true,false,false,worst,true);++cases;
    std::cout<<std::setprecision(12)<<"native frozen coupling configurations="<<cases<<" directions="<<4*cases
        <<" max_scaled_error="<<worst<<" cache invalidation/recovery PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
