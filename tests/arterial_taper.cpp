// Evaluate the wall law and its two spatial gradients at cells and faces.
// The analytical oracle uses the reference area, independently of Artery.
#include "VesselPlan.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

namespace {
void close(double value,double wanted,const char* key){
    if(!std::isfinite(value)||std::abs(value-wanted)>5e-13*std::max(1.,std::abs(wanted)))
        throw std::runtime_error(std::string("taper mismatch in ")+key);
}
YAML::Node config(){
    return YAML::Load(R"(
blood: {rho: 1060., mu: 0.0035, sigma: 0.5}
solver: {Period: 0.8}
network:
  - {label: taper, sn: 1, tn: 2, L: 0.08, M: 11, Rp: 0.005, Rd: 0.002,
     ff1: 300000., ff2: -900., ff3: 33700., Pd: 10665.78944, Pinit: 12000.,
     wellBalancedArtery: true}
)");
}
void verify(const std::string& profile,double rp,double rd,bool fixedWall){
    auto cfg=config();
    auto node=cfg["network"][0];
    node["Rp"]=rp;node["Rd"]=rd;
    if(!profile.empty())node["radiusType"]=profile;
    if(fixedWall){
        for(auto k:{"ff1","ff2","ff3"})node.remove(k);
        node["E"]=500000.;node["h0"]=.0004;
    }
    VesselPlan plan(cfg);const auto& v=*plan.view().front();
    const bool exponential=profile=="exp"||(profile.empty()&&!fixedWall);
    constexpr double length=.08,pi=std::numbers::pi;
    for(bool face:{false,true}){
        for(int i=0;i<v.M+int(face);++i){
            const double u=(i+(face?0.:.5))/v.M;
            double r=(1.-u)*rp+u*rd,rx=(rd-rp)/length;
            if(profile=="linear_area"){
                r=std::sqrt((1.-u)*rp*rp+u*rd*rd);
                rx=(rd*rd-rp*rp)/(2.*length*r);
            }else if(exponential){
                r=rp*std::pow(rd/rp,u);
                rx=r*std::log(rd/rp)/length;
            }
            const double a=pi*r*r;
            const double b=fixedWall ? 200./(.75*r) : 4./3.*(300000.*std::exp(-900.*r)+33700.);
            const double bx=fixedWall ? -b*rx/r : -3.6e8*std::exp(-900.*r)*rx;
            close(face?v.xInterface[i]:v.x0[i],u*length,"x");
            close(face?v.A0Interface[i]:v.A0[i],a,"reference area");
            close(face?v.betaInterface[i]:v.beta[i],b,"pressure scale");
            close(face?v.dbetadxInterface[i]:v.dbetadx[i],bx,"pressure gradient");
            close(face?v.dbetaDivideSqrtA0dxInterface[i]:v.dbetaDivideSqrtA0dx[i],
                  (bx-b*rx/r)/std::sqrt(a),"area-normalized gradient");
            if(!face)close(v.P[i],12000.,"initial pressure");
        }
    }
}
}
int main()try{
    for(bool fixedWall:{false,true})for(auto type:{"","linear","linear_area","exp"}){
        verify(type,.005,.002,fixedWall);
        verify(type,.002,.005,fixedWall);
        verify(type,.003,.003,fixedWall);
    }
    auto cfg=config();auto node=cfg["network"][0];
    node["radiusType"]="linear_area";
    node["xLists"]=YAML::Load("[0.,.04,.08]");
    node["RLists"]=YAML::Load("[.005,.004,.002]");
    node["M"]=2;
    try{VesselPlan plan(cfg);}
    catch(const std::invalid_argument& e){
        if(std::string(e.what()).find("linear_area")==std::string::npos)throw;
        std::cout<<"Arterial taper profiles and gradients passed\n";return 0;
    }
    throw std::runtime_error("ambiguous linear_area with tabulated radii");
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
