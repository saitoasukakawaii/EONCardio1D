#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/LoadedNetwork.hpp"
#include "eoncardio1d/AdaptiveStep.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
using namespace eon::cardio1d;
namespace fs=std::filesystem;
struct Inflow {
    Vector t,q;
    explicit Inflow(const fs::path& path) {
        std::ifstream in(path);double a,b;
        while(in>>a>>b){if(!std::isfinite(a)||!std::isfinite(b)||(!t.empty()&&a<=t.back()))throw std::invalid_argument("invalid inflow time series");t.push_back(a);q.push_back(b);}
        if(!in.eof()||t.size()<2||t.front()!=0||std::abs(q.front()-q.back())>1e-9)throw std::invalid_argument("invalid periodic inlet file");
    }
    double at(double time) const {
        const double phase=std::fmod(time,t.back());auto j=std::upper_bound(t.begin(),t.end(),phase)-t.begin();
        if(j==0||j==static_cast<long>(t.size()))return q.front();
        return std::lerp(q[j-1],q[j],(phase-t[j-1])/(t[j]-t[j-1]));
    }
};
int main(int argc,char** argv)try {
    if(argc<5||argc>6)throw std::invalid_argument("usage: boileau-loaded-network ORIGINAL.yaml dx cycles output.csv [--parallel]");
    const fs::path path=argv[1];const double dx=std::stod(argv[2]);const int cycles=std::stoi(argv[3]);
    if(!std::isfinite(dx)||dx<=0||cycles<=0||cycles>100)throw std::invalid_argument("invalid grid/cycles");
    auto cfg=YAML::LoadFile(path.string());auto vessels=cfg["network"];
    const double sigma=cfg["blood"]["sigma"].as<double>(.5);
    if(!std::isfinite(sigma)||std::abs(sigma)>=1.)throw std::invalid_argument("invalid Poisson ratio");
    std::map<std::size_t,Outlet> byNode;std::optional<Inflow> inlet;
    std::vector<std::string> labels;
    for(auto v:vessels){
        if(!v["R0"]||!v["E"]||!v["h0"]||v["viscoelastic"].as<bool>(false)||v["phi_visco"]||v["k_tissue"]||v["vesselType"].as<std::string>("artery")!="artery")throw std::invalid_argument("benchmark driver requires uniform elastic geometry");
        labels.push_back(v["label"].as<std::string>());const double L=v["L"].as<double>();
        const double cells=std::ceil(L/dx);if(!std::isfinite(cells)||cells>100000)throw std::invalid_argument("too many cells");v["M"]=std::max(4,int(cells));v["reconstruction"]="mc";v["Pinit"]=0.;
        if(v["inlet"].as<std::string>("")=="Q"){
            if(inlet)throw std::invalid_argument("one prescribed inflow supported");inlet.emplace(path.parent_path()/v["inlet file"].as<std::string>());v["inlet"]="external";
        }
        auto type=v["outletType"].as<std::string>("");
        if(type.empty())continue;
        const double p=v["Pout"].as<double>(0.);TerminalLoad law{};
        if(type=="wk3")law={v["R1"].as<double>(),v["R2"].as<double>(),v["Cc"].as<double>(),p};
        else if(type=="resistance")law={0.,v["R_TOT"].as<double>(),0.,p};
        else throw std::invalid_argument("unsupported outlet "+type);
        law.validate();if(!byNode.emplace(v["tn"].as<std::size_t>(),Outlet{law,p,0.}).second)throw std::invalid_argument("duplicate terminal");v["outletType"]="external";
    }
    if(!inlet||byNode.empty())throw std::invalid_argument("missing inlet or terminal loads");
    cfg["solver"]["Period"]=inlet->t.back();cfg["solver"]["Ccfl"]=.8;
    if(argc==6&&std::string(argv[5])!="--parallel")throw std::invalid_argument("unknown option");
    #ifndef _OPENMP
    if(argc==6)throw std::invalid_argument("parallel benchmark requires OpenMP build");
#endif
    cfg["solver"]["couplingParallel"]=argc==6;
    CoupledNetwork net(cfg);std::vector<Outlet> loads;
    for(const auto& p:net.ports())if(p.end==End::outlet)loads.push_back(byNode.at(p.node));
    std::ofstream out(argv[4]);if(!out)throw std::runtime_error("cannot open CSV");
    out<<std::setprecision(17)<<"cycle,phase,t,volume_1d,storage_load,net_in,net_distal,mass_error";
    for(auto& s:labels)out<<','<<s<<"_mid_p,"<<s<<"_mid_q,"<<s<<"_mid_area";
    for(std::size_t j=0;j<loads.size();++j)out<<",load"<<j<<"_pc,load"<<j<<"_q";
    out<<'\n';
    auto storage=[&]{long double s=0;for(auto& l:loads)s+=l.law.compliance*l.pc;return s;};
    long double initial=net.volume()+storage(),in=0,distal=0;double maxDrift=0,maxPressure=0;
    for(std::size_t j=0;j<vessels.size();++j){
        const auto v=vessels[j];const double R=v["R0"].as<double>(),beta=v["E"].as<double>()*v["h0"].as<double>()/((1.-sigma*sigma)*R);
        const double a=std::numbers::pi*R*R*std::pow(1.-(v["Pd"].as<double>(0.)+v["Pext"].as<double>(0.))/beta,2);
        const auto f=net.committedFields().at(j);
        if(std::any_of(f.area.begin(),f.area.end(),[&](double x){return std::abs(x-a)>1e-15*a;})||
           std::any_of(f.flow.begin(),f.flow.end(),[](double q){return q!=0.;}))throw std::runtime_error("incorrect zero-pressure initial state");
    }
    // Explicit initial inventory enables independent recomputation of the ledger.
    std::cout<<std::setprecision(17)<<"initial_inventory_m3="<<double(initial)<<'\n';
    std::size_t steps=0,rejects=0,iters=0;constexpr int samples=200;
    for(int beat=0;beat<cycles;++beat){
        for(int k=1;k<=samples;++k){
            const double phase=double(k)/samples,target=(beat+phase)*inlet->t.back();
            while(net.time()<target){
                const double dt=std::min(.75*net.maxDt(),target-net.time());
                auto r=retryStep(net.time(),dt,[&](double h){return advanceLoadedNetwork(net,loads,h,inlet->at(net.time()+.5*h));},RetryPolicy{std::min(dt,1e-13),.5,16});
                ++steps;rejects+=r.rejectedAttempts;iters+=r.result.iterations;
                std::size_t j=0;for(std::size_t p=0;p<net.ports().size();++p){
                    const auto& port=r.result.step.ports[p];if(net.ports()[p].end==End::inlet)in-=port.outwardVolume;
                    else{distal+=r.result.loads[j].distalVolume;maxPressure=std::max(maxPressure,std::abs(port.meanPressure-r.result.loads[j++].pressure));}
                }
                maxDrift=std::max(maxDrift,double(std::abs(net.volume()+storage()-initial-in+distal)));
            }
            out<<beat+1<<','<<phase<<','<<net.time()<<','<<net.volume()<<','<<double(storage())<<','<<double(in)<<','<<double(distal)<<','<<double(net.volume()+storage()-initial-in+distal);
            const auto fields=net.committedFields();for(std::size_t j=0;j<fields.size();++j){
                const auto& f=fields[j];const auto v=vessels[j];const auto n=f.area.size();
                const double A=.5*(f.area[(n-1)/2]+f.area[n/2]),Q=.5*(f.flow[(n-1)/2]+f.flow[n/2]);
                // Midpoint pressure uses the same uniform elastic tube law.
                const double R=v["R0"].as<double>(),A0=std::numbers::pi*R*R;
                const double beta=v["E"].as<double>()*v["h0"].as<double>()/((1.-sigma*sigma)*R);
                const double pressure=v["Pd"].as<double>(0.)+v["Pext"].as<double>(0.)+beta*(std::sqrt(A/A0)-1.);
                out<<','<<pressure<<','<<Q<<','<<A;
            }
            for(auto& l:loads)out<<','<<l.pc<<','<<l.q;out<<'\n';
        }
    }
    out.close();if(!out||maxDrift>1e-12||maxPressure>1e-5)throw std::runtime_error("network ledger failed");
    std::cout<<std::setprecision(17)<<"cycles="<<cycles<<" steps="<<steps<<" retries="<<rejects<<" Newton_iterations="<<iters<<" max_mass_drift_m3="<<maxDrift<<" max_pressure_residual_pa="<<maxPressure<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
