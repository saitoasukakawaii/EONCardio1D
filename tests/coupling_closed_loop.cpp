#include <eoncardio1d/Cardio0DBridge.hpp>
#include <yaml-cpp/yaml.h>
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;
// Synthetic topology/numerics benchmark, not a published physiological model.
Config closedConfig() {
    Config c;
    auto storage=[&](std::string name,double p,double elastance,Activation act=Activation::passive,double active=0.) {
        Node n; n.name=std::move(name); n.ep=elastance;n.ea=active;n.activation=act;n.vinit=p/elastance+20.;n.v0=20.;
        c.nodes.push_back(n);
    };
    auto junction=[&](std::string name){Node n;n.name=std::move(name);n.activation=Activation::junction;c.nodes.push_back(n);};
    auto resistor=[&](std::string name,std::string a,std::string b,double R,bool valve=false){Branch e;e.name=name;e.from=a;e.to=b;e.r=R;e.valve=valve;c.branches.push_back(e);};
    storage("LA",8.,0.15,Activation::atrium,0.1);storage("LV",8.,0.12,Activation::ventricle,1.5);
    storage("RA",5.,0.12,Activation::atrium,0.08);storage("RV",5.,0.10,Activation::ventricle,0.5);
    storage("AO",pressureToMmHg(10000.),0.8);storage("PA",15.,0.2);
    storage("BED",pressureToMmHg(10000.),0.3);storage("SV",pressureToMmHg(1000.),0.1);
    for(auto name:{"Ain","Aout","Vin","Vout"}) junction(name);
    resistor("MV","LA","LV",0.03,true);resistor("AV","LV","AO",0.03,true);
    resistor("TV","RA","RV",0.03,true);resistor("PV","RV","PA",0.03,true);
    resistor("lung","PA","LA",0.15);resistor("aIn","AO","Ain",0.1);
    resistor("aOut","Aout","BED",0.1);resistor("micro","BED","SV",1.);
    resistor("vIn","SV","Vin",0.1);resistor("vOut","Vout","RA",0.1);
    return c;
}
int main() try {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 20, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)");
    CoupledNetwork one(cfg);
    Cardio0DBridge zero(closedConfig(),one.ports(),{{1,"Ain"},{2,"Aout"},{3,"Vin"},{4,"Vout"}});
    const double V=one.volume()+zero.volume(); Vector guess(4,0.);
    for(int i=0;i<20;++i) {
        const double dt=0.2*one.maxDt();
        auto step=advanceClosedLoop(one,zero,dt,guess,Vector(4,1e-6),Vector(4,1e4),0.5,1e-8,1e-10);
        guess=step.nonlinear.x;
        if(std::abs(one.volume()+zero.volume()-V)>2e-9 || one.time()!=zero.time())
            throw std::runtime_error("closed-loop mass/time mismatch");
    }
    std::cout<<"synthetic 0D-1D closed-loop checks passed\n";return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
