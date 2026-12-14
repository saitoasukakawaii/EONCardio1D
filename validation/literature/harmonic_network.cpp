// LITVAL-09/10: new native single-vessel and asymmetric Y + RCR cases.
// Linear reference is computed independently in Python. No author data claim.
#include <eoncardio1d/LoadedNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace eon::cardio1d;
int main(int argc,char** argv) try {
    if(argc!=5)throw std::invalid_argument("usage: literature-harmonic-network tube|y CELLS FREQUENCY output.csv");
    const std::string kind=argv[1];const int n=std::stoi(argv[2]);const double f=std::stod(argv[3]);
    if((kind!="tube"&&kind!="y")||n<20||n>320||n%2||!std::isfinite(f)||f<1||f>10)
        throw std::invalid_argument("invalid case/resolution/frequency");
    const double period=1/f,omega=2*std::numbers::pi*f;
    constexpr double pbase=10000.,amp=1e-8;
    auto cfg=YAML::Load("blood: {rho: 1060, mu: 0.004, sigma: 0.5}\nsolver: {Ccfl: 0.5, couplingConservativeJunctions: true}\n");
    cfg["solver"]["Period"]=period;
    auto vessel=[&](const char* name,int sn,int tn,double L,double r,bool inlet,bool outlet){
        auto v=YAML::Load("{E: 700000, hR: 0.1, Pd: 10000, Pinit: 10000, gamma_profile: 2, reconstruction: mc, wellBalancedArtery: true}");
        v["label"]=name;v["sn"]=sn;v["tn"]=tn;v["L"]=L;v["R0"]=r;v["M"]=n;
        if(inlet)v["inlet"]="external";
        if(outlet)v["outletType"]="external";
        cfg["network"].push_back(v);
    };
    vessel("root",1,2,.1,.003,true,kind=="tube");
    if(kind=="y"){vessel("left",2,3,.08,.0025,false,true);vessel("right",2,4,.12,.002,false,true);}
    CoupledNetwork net(cfg);
    std::vector<Outlet> loads;
    for(const auto& p:net.ports())if(p.end==End::outlet){
        const bool right=p.node==4;
        loads.push_back({{right?3e8:2e8,right?1.4e9:1e9,right?1.2e-10:1e-10,pbase},pbase,0.});
    }
    if(loads.size()!=(kind=="tube"?1u:2u))throw std::logic_error("unexpected topology");
    auto storage=[&]{long double v=0.;for(const auto& l:loads)v+=l.law.compliance*(l.pc-pbase);return v;};
    const long double initial=net.volume()+storage();long double supplied=0.,distal=0.;
    double drift=0.,pressureResidual=0.;
    std::ofstream out(argv[4]);if(!out)throw std::runtime_error("CSV open failed");
    out<<std::setprecision(17)<<"cycle,phase,t,volume_1d,storage_load,cumulative_in,cumulative_distal";
    for(const auto& v:net.committedFields())out<<','<<v.label<<"_p,"<<v.label<<"_q";
    for(const auto& p:net.ports())if(p.end==End::outlet)out<<",pc_"<<p.node;
    out<<'\n';
    constexpr int cycles=30,samples=128;
    for(int c=0;c<cycles;++c)for(int j=1;j<=samples;++j){
        const double target=period*(c+double(j)/samples);
        while(net.time()<target){
            const double t=net.time(),h=std::min(.75*net.maxDt(),target-t);
            if(t+h<=t)throw std::runtime_error("unrepresentable step");
            const double q=amp*std::cos(omega*(t+.5*h));
            const auto step=advanceLoadedNetworkDirect(net,loads,h,q);
            supplied+=h*q;
            std::size_t k=0;
            for(const auto& p:net.ports())if(p.end==End::outlet){
                const auto index=&p-net.ports().data();
                pressureResidual=std::max(pressureResidual,std::abs(step.step.ports[index].meanPressure-step.loads[k].pressure));
                distal+=step.loads[k++].distalVolume;
            }
            drift=std::max(drift,double(std::abs(net.volume()+storage()-initial-supplied+distal)));
        }
        // Keep last three complete cycles; cumulative ledger still spans all cycles.
        if(c<cycles-3)continue;
        out<<c+1<<','<<double(j)/samples<<','<<net.time()<<','<<net.volume()<<','<<double(storage())<<','<<double(supplied)<<','<<double(distal);
        for(const auto& v:net.committedFields()){
            if(v.staticPressurePa.size()!=v.area.size())throw std::logic_error("static pressure unavailable");
            const auto m=v.area.size()/2;
            out<<','<<.5*(v.staticPressurePa[m-1]+v.staticPressurePa[m])<<','<<.5*(v.flow[m-1]+v.flow[m]);
        }
        for(const auto& l:loads)out<<','<<l.pc;out<<'\n';
    }
    out.close();if(!out)throw std::runtime_error("CSV write failed");
    std::cout<<std::setprecision(17)<<"initial_volume_m3="<<double(initial)<<" max_mass_m3="<<drift<<" max_pressure_residual_pa="<<pressureResidual<<'\n';
    if(drift>1e-14||pressureResidual>1e-5)throw std::runtime_error("native harmonic ledger failed");
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
