// A manufactured small-amplitude closed loop using BOTH production kernels.
// Not a reproduction of a human circulation or a substitute for author data.
#include <eoncardio1d/Cardio0DBridge.hpp>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace eon::cardio1d;
using namespace eon::cardio;
constexpr double pbase=10000., delta=20., C=2e-10, R=2e8;
constexpr double radius=.003, young=700000., wall=.0003, sigma=.5;
Config reservoirs() {
    Config cfg;
    for(int k=0;k<2;++k) {
        Node c;c.name=k?"right":"left";c.activation=Activation::passive;
        const double c_ml=C*1e6*pressureToSI(1.);
        c.ep=1./c_ml;c.vinit=pressureToMmHg(pbase+(k?-delta:delta))*c_ml;
        cfg.nodes.push_back(c);
    }
    for(int k=0;k<2;++k) {
        Node j;j.name=k?"J2":"J1";j.activation=Activation::junction;
        cfg.nodes.push_back(j);
        Branch b;b.name=k?"R2":"R1";b.from=j.name;b.to=k?"right":"left";
        b.r=R*1e-6/pressureToSI(1.);cfg.branches.push_back(b);
    }
    return cfg;
}
int main(int argc,char** argv) try {
    if(argc!=3)throw std::invalid_argument("usage: literature-linear-closed-loop CELLS output.csv");
    const int n=std::stoi(argv[1]);
    if(n<20||n>2000||n%4)throw std::invalid_argument("grid size divisible by four in [20,2000] required");
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, Pinit: 10000, gamma_profile: 2, reconstruction: mc, inlet: external, outletType: external}
)");
    cfg["network"][0]["M"]=n;
    CoupledNetwork one(cfg);
    Cardio0DBridge zero(reservoirs(),one.ports(),{{1,"J1"},{2,"J2"}});
    const double initial=one.volume()+zero.volume();
    const double area0=std::numbers::pi*radius*radius;
    const double beta=young*wall/((1.-sigma*sigma)*radius);
    std::ofstream out(argv[2]);
    if(!out)throw std::runtime_error("cannot open evidence");
    out<<std::setprecision(17)<<"t,p_left,p_right,p_quarter,p_mid,q_mid,volume_0d,volume_1d\n";
    auto record=[&] {
        const auto fields=one.committedFields();
        if(fields.size()!=1||fields[0].area.size()!=static_cast<std::size_t>(n))
            throw std::runtime_error("unexpected native mesh");
        const auto& f=fields[0];
        const auto p=[&](int k){return pbase+beta*(std::sqrt(f.area[k]/area0)-1.);};
        out<<one.time()<<','<<pressureToSI(zero.state().p.at(0))<<','
           <<pressureToSI(zero.state().p.at(1))<<','<<.5*(p(n/4-1)+p(n/4))<<','
           <<.5*(p(n/2-1)+p(n/2))<<','
           <<.5*(f.flow[n/2-1]+f.flow[n/2])<<','<<zero.volume()<<','<<one.volume()<<'\n';
    };
    Vector guess(2,0.);std::size_t steps=0;double maxDrift=0.;
    record();
    for(int k=1;k<=200;++k) {
        const double target=.2*k/200.;
        while(one.time()<target) {
            const double dt=std::min(.5*one.maxDt(),target-one.time());
            const auto result=advanceClosedLoop(one,zero,dt,guess,Vector(2,1e-7),
                                                Vector(2,1000.),.8,1e-8,1e-13);
            guess=result.nonlinear.x;
            ++steps;
            maxDrift=std::max(maxDrift,std::abs(one.volume()+zero.volume()-initial));
            if(one.time()!=zero.time()||maxDrift>1e-13||steps>200000)
                throw std::runtime_error("closed loop inventory or clock failure");
        }
        record();
    }
    out.close();if(!out)throw std::runtime_error("CSV output failed");
    std::cout<<std::setprecision(17)<<"cells="<<n<<" steps="<<steps
             <<" max_mass_drift_m3="<<maxDrift<<'\n';
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
