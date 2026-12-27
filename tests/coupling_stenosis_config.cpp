#include "ArteryNode.h"
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
YAML::Node config(){return YAML::Load(R"(
blood: {rho: 1060., mu: 0.004}
solver: {Period: 1.0}
network:
  - {label: up, sn: 1, tn: 2, R0: 0.003, stenosis: true, stenosis rate: 0.8, Ls: 0.006}
  - {label: down, sn: 2, tn: 3, R0: 0.003}
)");}
std::vector<NetNode> parse(const YAML::Node& cfg){
    std::vector<NetNode> nodes;
    makeTopology(cfg["network"],nodes);
    setJunctionsType(cfg,nodes);
    return nodes;
}
template<class F> void rejects(F modify){
    auto cfg=config();modify(cfg);
    bool failed=false;
    try{(void)parse(cfg);}catch(const std::exception&){failed=true;}
    require(failed,"invalid stenosis configuration accepted");
}
void verify(const NetNode& n,double radius,double rate,bool inertia=true){
    const double a0=std::numbers::pi*radius*radius,a=a0*(1.-rate);
    const double l=8*std::numbers::pi*.004*(.83*.006+1.64*2*std::sqrt(a/std::numbers::pi))/(a*a);
    const double q=.76*1060*std::pow(1/a-1/a0,2),m=1.2*1060*.006/a0;
    require(n.boundaryType==NodeBase::STENOSIS&&n.Qold==0.,"stenosis initialization/dispatch");
    require(std::abs(n.coef1/l-1)<2e-14&&std::abs(n.coef2/q-1)<2e-14&&(inertia ? std::abs(n.coef3/m-1)<2e-14 : n.coef3==0.),"configured coefficients");
}
int main()try{
    auto cfg=config();verify(parse(cfg).at(1),.003,.8);
    for(bool enabled:{true,false}) {
        cfg["network"][0]["stenosis_inertia"]=enabled;
        verify(parse(cfg).at(1),.003,.8,enabled);
    }
    cfg=config();
    cfg["network"][0].remove("stenosis rate");
    cfg["network"][0]["As"]=.2*std::numbers::pi*.003*.003;
    verify(parse(cfg).at(1),.003,.8);
    cfg=config();cfg["network"][0].remove("R0");
    cfg["network"][0]["xLists"]=YAML::Load("[0.,0.03]");
    cfg["network"][0]["RLists"]=YAML::Load("[0.004,0.002]");
    verify(parse(cfg).at(1),.002,.8);
    for(double x:{-1.,1.,2.})rejects([&](auto& c){c["network"][0]["stenosis rate"]=x;});
    rejects([](auto& c){c["network"][0]["As"]=1e-6;});
    rejects([](auto& c){c["network"][0].remove("stenosis rate");});
    rejects([](auto& c){c["network"][0]["Ls"]=-1.;});
    rejects([](auto& c){c["network"][0]["R0"]=0.;});
    rejects([](auto& c){c["network"][0]["R_distal"]=0.;});
    rejects([](auto& c){c["network"][1]["R_proximal"]=1e6;});
    rejects([](auto& c){c["network"][0]["vesselType"]="vein";});
    rejects([](auto& c){c["network"][1]["vesselType"]="vein";});
    rejects([](auto& c){c["network"][0]["stenosis_inertia"]="maybe";});
    rejects([](auto& c){c["network"][1]["stenosis_inertia"]=false;});
    rejects([](auto& c){c["network"][0]["stenosis"]=false;c["network"][0]["stenosis_inertia"]=true;});
    rejects([](auto& c){c["network"][0]["stenosis"]="invalid";});
    // The second vessel is terminal in config(). Add a third vessel and
    // all loss parameters before expecting the downstream stenosis to work.
    auto downstreamOnly=config();
    downstreamOnly["network"][0]["stenosis"]=false;
    downstreamOnly["network"][1]["stenosis"]=true;
    downstreamOnly["network"][1]["stenosis rate"]=.8;
    downstreamOnly["network"][1]["Ls"]=.006;
    downstreamOnly["network"].push_back(YAML::Load("{label: tail, sn: 3, tn: 4, R0: 0.003}"));
    const auto downstreamNodes=parse(downstreamOnly);
    require(downstreamNodes.at(1).boundaryType!=NodeBase::STENOSIS,"unexpected upstream stenosis");
    verify(downstreamNodes.at(2),.003,.8);
    // Even a completely specified loss law is invalid on a terminal node.
    rejects([](auto& c){
        c["network"][0]["stenosis"]=false;c["network"][1]["stenosis"]=true;
        c["network"][1]["stenosis rate"]=.8;c["network"][1]["Ls"]=.006;
    });
    rejects([](auto& c){c["network"].push_back(YAML::Load("{label: branch, sn: 2, tn: 4, R0: 0.003}"));});
    // Failed reinitialization must not overwrite accepted coefficients/history.
    auto nodes=parse(config());
    auto& n=nodes.at(1);n.Qold=2e-6;
    const double k1=n.coef1,k2=n.coef2,k3=n.coef3;
    auto invalid=config();invalid["network"][0]["Ls"]=-1.;
    bool failed=false;
    try{n.initialStenosis(invalid,invalid["network"][0]);}catch(const std::exception&){failed=true;}
    require(failed&&n.Qold==2e-6&&n.coef1==k1&&n.coef2==k2&&n.coef3==k3&&n.boundaryType==NodeBase::STENOSIS,
            "failed reinitialization changed state");
    std::cout<<"stenosis configuration: signed loss modes, invalid configurations and atomic initialization\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
