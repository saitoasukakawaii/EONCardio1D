#include <eoncardio1d/CoupledNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <vector>
using namespace eon::cardio1d;
int main() try {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: root, sn: 1, tn: 2, L: 0.01, M: 10, Rp: 0.003, Rd: 0.0028, E: 700000, h0: 0.00025, Pd: 10000, inlet: external, wellBalancedArtery: true}
  - {label: left, sn: 2, tn: 3, L: 0.01, M: 2, xLists: [0., 0.005, 0.01], RLists: [0.0028, 0.0026, 0.0025], hLists: [0.00025,0.0003,0.00022], E: 700000, Pd: 10000, outletType: external, wellBalancedArtery: true}
  - {label: right, sn: 2, tn: 4, L: 0.01, M: 10, Rp: 0.0028, Rd: 0.0026, E: 700000, h0: 0.00025, Pd: 10000, outletType: external, wellBalancedArtery: true}
)");
    CoupledNetwork net(cfg);
    double v0=net.volume(),maxq=0, maxdv=0;
    auto a0=net.committedFields();
    for(const auto& v:a0){
        if(v.positionM.size()!=v.area.size()||v.staticPressurePa.size()!=v.area.size())
            throw std::runtime_error("native field sizes");
        for(std::size_t k=0;k<v.area.size();++k){
            if(std::abs(v.staticPressurePa[k]-10000.)>1e-8||v.positionM[k]<=0.||
               (k&&v.positionM[k]<=v.positionM[k-1]))
                throw std::runtime_error("native rest pressure or coordinate");
        }
    }
    std::vector<PortCommand> rest,load;
    for(auto p:net.ports()) {rest.push_back({p.node,Control::pressure,10000.});
        load.push_back({p.node,Control::outflow,p.end==End::inlet?-2e-8:5e-9});}
    for(int k=0;k<12;++k){
        auto s=net.trialWindow(.5*net.maxDt(),rest,.5); net.commit();
        for(auto p:s.ports)maxdv=std::max(maxdv,std::abs(p.outwardVolume));
        auto v=net.committedFields();
        for(const auto& f:v)for(double p:f.staticPressurePa)
            if(std::abs(p-10000.)>1e-6)throw std::runtime_error("native static pressure drift");
        for(size_t i=0;i<v.size();++i)for(size_t j=0;j<v[i].area.size();++j){
            maxq=std::max(maxq,std::abs(v[i].flow[j]));
            if(std::abs(v[i].area[j]/a0[i].area[j]-1)>1e-10)throw std::runtime_error("rest area drift");
        }
    }
    if(maxq>1e-13||maxdv>1e-16||std::abs(net.volume()-v0)>1e-12*v0)
        throw std::runtime_error("tapered static pressure balance");
    double loadedResidual=0,loadedFlow=0;
    for(int k=0;k<12;++k){
        auto s=net.trialWindow(1.2*net.maxDt(),load,.5);
        loadedResidual=std::max(loadedResidual,std::abs(s.volumeResidual));net.commit();
        for(auto v:net.committedFields())for(auto q:v.flow)loadedFlow=std::max(loadedFlow,std::abs(q));
    }
    if(loadedResidual>1e-12*v0||loadedFlow<=1e-12)throw std::runtime_error("loaded tapered conservation");
    auto bad=YAML::Clone(cfg);bad["network"][1]["hLists"][1]=0.;
    bool reject=false;try{CoupledNetwork n(bad);}catch(const std::exception&){reject=true;}
    if(!reject)throw std::runtime_error("invalid thickness accepted");
    std::cout<<std::setprecision(17)<<"BALANCED_TAPER_PASS rest_q="<<maxq<<" rest_transfer="<<maxdv
             <<" loaded_mass_residual="<<loadedResidual<<" loaded_q="<<loadedFlow<<"\n";
    return 0;
} catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
