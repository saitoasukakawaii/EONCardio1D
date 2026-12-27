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
// Independent linear-taper elastic geometry, including native default wall thickness.
struct Geometry {
    std::string label;
    double length, proximal, distal, young, external, diastolic, sigma, h0, hRatio;
    std::size_t cells;
    double radius(std::size_t j) const {return proximal+(distal-proximal)*(j+.5)/cells;}
    double beta(std::size_t j) const {
        const double r=radius(j);
        const double h=h0>0?h0:(hRatio>0?hRatio*r:r*(.2802*std::exp(-505.3*r)+.1324*std::exp(-11.14*r)));
        return young*h/((1.-sigma*sigma)*r);
    }
    double area0(std::size_t j) const {const double r=radius(j);return std::numbers::pi*r*r;}
    double initialArea(std::size_t j,double p) const {
        const double ratio=1.+(p-external-diastolic)/beta(j);
        if(!(ratio>0))throw std::invalid_argument("initial pressure outside tube law: "+label);
        return area0(j)*ratio*ratio;
    }
    double pressure(std::size_t j,double a) const {return external+diastolic+beta(j)*(std::sqrt(a/area0(j))-1.);}
};
// Keep the original Windows path through opening the file. Narrowing a path
// before YAML::LoadFile can corrupt it when the checkout has a non-ASCII name.
static YAML::Node readYaml(const fs::path& file) {
    std::ifstream input(file);
    if(!input) {
        const auto bytes=file.u8string();
        throw YAML::BadFile(std::string(bytes.begin(),bytes.end()));
    }
    return YAML::Load(input);
}
#ifdef _WIN32
int wmain(int argc,wchar_t** argv)try {
#else
int main(int argc,char** argv)try {
#endif
    if(argc<5)throw std::invalid_argument("usage: boileau-loaded-network ORIGINAL.yaml dx cycles output.csv [--parallel] [--balanced] [--strict-junction] [--direct-terminal] [--initial-pressure PA] [--initial-load-pressure PA] [--mesh-plan YAML] [--local-time FACTOR] [--reuse-junctions] [--cfl-profile CSV]");
    const fs::path path=argv[1];const double dx=std::stod(argv[2]);const int cycles=std::stoi(argv[3]);
    if(!std::isfinite(dx)||dx<=0||cycles<=0||cycles>100)throw std::invalid_argument("invalid grid/cycles");
    bool parallel=false, balanced=false, strictJunction=false, directTerminal=false, reuseJunctions=false;double initialPressure=0.;std::optional<double> initialLoadPressure;std::optional<fs::path> meshPlan,cflProfile;double localFactor=0.;
    for(int i=5;i<argc;++i) {
        const auto arg=fs::path(argv[i]).string();
        if(arg=="--parallel")parallel=true;
        else if(arg=="--balanced")balanced=true;
        else if(arg=="--strict-junction")strictJunction=true;
        else if(arg=="--direct-terminal")directTerminal=true;
        else if(arg=="--reuse-junctions")reuseJunctions=true;
        else if(arg=="--local-time" && i+1<argc) {
            if(localFactor!=0.)throw std::invalid_argument("duplicate LTS factor");
            localFactor=std::stod(argv[++i]);
            if(!std::isfinite(localFactor)||localFactor<1.||localFactor>64.)throw std::invalid_argument("LTS factor must be in [1,64]");
        }
        else if(arg=="--cfl-profile" && i+1<argc) {
            if(cflProfile)throw std::invalid_argument("duplicate CFL profile");cflProfile=argv[++i];
        }
        else if(arg=="--mesh-plan" && i+1<argc) {
            if(meshPlan)throw std::invalid_argument("duplicate mesh plan");meshPlan=argv[++i];
        }
        else if(arg=="--initial-pressure" && i+1<argc)initialPressure=std::stod(argv[++i]);
        else if(arg=="--initial-load-pressure" && i+1<argc)initialLoadPressure=std::stod(argv[++i]);
        else throw std::invalid_argument("unknown option: "+arg);
    }
    if(localFactor>0.&&(!strictJunction||!directTerminal))throw std::invalid_argument("LTS benchmark requires strict junction and direct terminal options");
    if(reuseJunctions&&localFactor==0.)throw std::invalid_argument("junction reuse requires LTS");
    if(cflProfile&&*cflProfile==fs::path(argv[4]))throw std::invalid_argument("CFL profile must differ from trajectory file");
    if(!std::isfinite(initialPressure)||(initialLoadPressure&&!std::isfinite(*initialLoadPressure)))throw std::invalid_argument("invalid initial pressure");
    auto cfg=readYaml(path);auto vessels=cfg["network"];
    std::map<std::string,int> cellOverrides;
    if(meshPlan) {
        const auto plan=readYaml(*meshPlan);
        if(!plan.IsMap()||plan.size()==0)throw std::invalid_argument("mesh plan must be a nonempty label-to-cell-count map");
        for(const auto& entry:plan) {
            const auto label=entry.first.as<std::string>();const int count=entry.second.as<int>();
            if(label.empty()||count<4||count>100000||!cellOverrides.emplace(label,count).second)
                throw std::invalid_argument("invalid or duplicate mesh-plan entry: "+label);
        }
    }
    const double sigma=cfg["blood"]["sigma"].as<double>(.5);
    if(!std::isfinite(sigma)||std::abs(sigma)>=1.)throw std::invalid_argument("invalid Poisson ratio");
    std::map<std::size_t,Outlet> byNode;std::optional<Inflow> inlet;
    std::vector<Geometry> geometry;std::vector<std::string> labels;
    for(auto v:vessels){
        if(!v["E"]||(!v["R0"]&&(!v["Rp"]||!v["Rd"]))||v["xLists"]||v["RLists"]||v["hLists"]||v["viscoelastic"].as<bool>(false)||v["phi_visco"]||v["k_tissue"]||v["vesselType"].as<std::string>("artery")!="artery")throw std::invalid_argument("benchmark driver requires elastic uniform or linear-taper geometry");
        const auto radiusType=v["radiusType"].as<std::string>("linear");
        if(radiusType!="linear"&&radiusType!="LINEAR")throw std::invalid_argument("benchmark driver requires linear radius");
        labels.push_back(v["label"].as<std::string>());const double L=v["L"].as<double>();
        const double cells=std::ceil(L/dx);if(!std::isfinite(cells)||cells<1||cells>100000)throw std::invalid_argument("invalid cell count");
        int n=std::max(4,int(cells));
        if(const auto it=cellOverrides.find(labels.back());it!=cellOverrides.end()) {
            if(it->second<n)throw std::invalid_argument("mesh plan cannot coarsen: "+labels.back());
            n=it->second;cellOverrides.erase(it);
        }
        v["M"]=n;v["reconstruction"]="mc";v["Pinit"]=initialPressure;
        if(balanced)v["wellBalancedArtery"]=true;
        const double rp=v["R0"]?v["R0"].as<double>():v["Rp"].as<double>();
        const double rd=v["R0"]?rp:v["Rd"].as<double>();
        geometry.push_back({labels.back(),L,rp,rd,v["E"].as<double>(),v["Pext"].as<double>(0.),v["Pd"].as<double>(0.),sigma,v["h0"].as<double>(0.),v["hR"].as<double>(0.),static_cast<std::size_t>(n)});
        if(v["inlet"].as<std::string>("")=="Q"){
            if(inlet)throw std::invalid_argument("one prescribed inflow supported");inlet.emplace(path.parent_path()/fs::u8path(v["inlet file"].as<std::string>()));v["inlet"]="external";
        }
        auto type=v["outletType"].as<std::string>("");
        if(type.empty())continue;
        const double p=v["Pout"].as<double>(0.);TerminalLoad law{};
        if(type=="wk3")law={v["R1"].as<double>(),v["R2"].as<double>(),v["Cc"].as<double>(),p};
        else if(type=="resistance")law={0.,v["R_TOT"].as<double>(),0.,p};
        else throw std::invalid_argument("unsupported outlet "+type);
        law.validate();if(!byNode.emplace(v["tn"].as<std::size_t>(),Outlet{law,law.compliance>0?initialLoadPressure.value_or(p):p,0.}).second)throw std::invalid_argument("duplicate terminal");v["outletType"]="external";
    }
    if(!cellOverrides.empty())throw std::invalid_argument("unknown vessel in mesh plan: "+cellOverrides.begin()->first);
    if(!inlet||byNode.empty())throw std::invalid_argument("missing inlet or terminal loads");
    cfg["solver"]["Period"]=inlet->t.back();cfg["solver"]["Ccfl"]=.8;
    #ifndef _OPENMP
    if(parallel)throw std::invalid_argument("parallel benchmark requires OpenMP build");
#endif
    cfg["solver"]["couplingParallel"]=parallel;
    cfg["solver"]["couplingConservativeJunctions"]=strictJunction;
    if(reuseJunctions)cfg["solver"]["couplingReuseLocalJunctions"]=true;
    CoupledNetwork net(cfg);std::vector<Outlet> loads;
    for(const auto& p:net.ports())if(p.end==End::outlet)loads.push_back(byNode.at(p.node));
    std::ofstream out{fs::path(argv[4])};if(!out)throw std::runtime_error("cannot open CSV");
    out<<std::setprecision(17)<<"cycle,phase,t,volume_1d,storage_load,net_in,net_distal,mass_error";
    for(auto& s:labels)out<<','<<s<<"_mid_p,"<<s<<"_mid_q,"<<s<<"_mid_area";
    for(std::size_t j=0;j<loads.size();++j)out<<",load"<<j<<"_pc,load"<<j<<"_q";
    out<<'\n';
    auto storage=[&]{long double s=0;for(auto& l:loads)s+=l.law.compliance*l.pc;return s;};
    long double initial=net.volume()+storage(),in=0,distal=0;double maxDrift=0,maxPressure=0;
    const auto initialFields=net.committedFields();
    long double independentInitial=storage();
    for(std::size_t j=0;j<geometry.size();++j){
        const auto& g=geometry[j];const auto& f=initialFields.at(j);
        if(f.label!=g.label||f.area.size()!=g.cells||f.flow.size()!=g.cells)throw std::runtime_error("geometry order/shape mismatch");
        for(std::size_t k=0;k<g.cells;++k){
            const double a=g.initialArea(k,initialPressure);
            if(std::abs(f.area[k]-a)>1e-12*a||f.flow[k]!=0.)throw std::runtime_error("incorrect initial pressure state: "+g.label);
            independentInitial+=static_cast<long double>(a)*g.length/g.cells;
        }
    }
    if(std::abs(independentInitial-initial)>1e-12L*initial)throw std::runtime_error("initial geometry inventory mismatch");
    std::size_t cellCount=0;for(const auto& g:geometry)cellCount+=g.cells;
    std::cout<<"vessels="<<geometry.size()<<" cells="<<cellCount<<" outlets="<<loads.size()
             <<" well_balanced="<<balanced<<" strict_junction="<<strictJunction<<" direct_terminal="<<directTerminal<<"\n";
    // Emit exact mesh counts in configuration order for independent audits.
    if(meshPlan)for(const auto& g:geometry)std::cout<<"mesh_cells "<<std::quoted(g.label)<<' '<<g.cells<<'\n';
    // Explicit initial inventory enables independent recomputation of the ledger.
    std::cout<<std::setprecision(17)<<"initial_pressure_pa="<<initialPressure<<" initial_inventory_m3="<<double(initial)<<'\n';
    std::size_t steps=0,rejects=0,iters=0,networkTrials=0,localTicks=0,cellUpdates=0,allFastUpdates=0;constexpr int samples=200;
    const auto cflStart=net.committedCfl();auto cflMin=cflStart;
    double maxLocalMass=0.;
    std::size_t junctionSolves=0,junctionReuses=0;
    const auto recordCfl=[&]{if(cflProfile){auto now=net.committedCfl();for(std::size_t i=0;i<now.size();++i)cflMin[i].limit=std::min(cflMin[i].limit,now[i].limit);}};
    for(int beat=0;beat<cycles;++beat){
        for(int k=1;k<=samples;++k){
            const double phase=double(k)/samples,target=(beat+phase)*inlet->t.back();
            while(net.time()<target){
                const double dt=std::min((localFactor>0.?localFactor:.75)*net.maxDt(),target-net.time());
                if(localFactor>0.) {
                    auto r=retryStep(net.time(),dt,[&](double h){return advanceLoadedNetworkLocal(net,loads,h,inlet->at(net.time()+.5*h));},RetryPolicy{std::min(dt,1e-13),.5,16});
                    const auto& t=r.result;++steps;rejects+=r.rejectedAttempts;++networkTrials;
                    localTicks+=t.step.substeps;cellUpdates+=t.cellUpdates;allFastUpdates+=t.synchronousCellUpdates;
                    maxLocalMass=std::max(maxLocalMass,t.maxLocalVolumeResidual);
                    junctionSolves+=t.junctionSolves;junctionReuses+=t.junctionReuses;
                    std::size_t j=0;for(std::size_t p=0;p<net.ports().size();++p){
                        if(net.ports()[p].end==End::inlet)in-=t.step.ports[p].outwardVolume;
                        else{distal+=t.loads[j].distalVolume;maxPressure=std::max(maxPressure,t.loads[j++].maxPressureResidual);}
                    }
                }else {
                    auto r=retryStep(net.time(),dt,[&](double h){return directTerminal?advanceLoadedNetworkDirect(net,loads,h,inlet->at(net.time()+.5*h)):advanceLoadedNetwork(net,loads,h,inlet->at(net.time()+.5*h));},RetryPolicy{std::min(dt,1e-13),.5,16});
                    ++steps;rejects+=r.rejectedAttempts;iters+=r.result.iterations;networkTrials+=r.result.networkTrials;
                    std::size_t j=0;for(std::size_t p=0;p<net.ports().size();++p){
                        const auto& port=r.result.step.ports[p];if(net.ports()[p].end==End::inlet)in-=port.outwardVolume;
                        else{distal+=r.result.loads[j].distalVolume;maxPressure=std::max(maxPressure,std::abs(port.meanPressure-r.result.loads[j++].pressure));}
                    }
                }
                maxDrift=std::max(maxDrift,double(std::abs(net.volume()+storage()-initial-in+distal)));
            }
            recordCfl();
            out<<beat+1<<','<<phase<<','<<net.time()<<','<<net.volume()<<','<<double(storage())<<','<<double(in)<<','<<double(distal)<<','<<double(net.volume()+storage()-initial-in+distal);
            const auto fields=net.committedFields();for(std::size_t j=0;j<fields.size();++j){
                const auto& f=fields[j];const auto& g=geometry[j];const auto n=f.area.size();
                const double A=.5*(f.area[(n-1)/2]+f.area[n/2]),Q=.5*(f.flow[(n-1)/2]+f.flow[n/2]);
                // Evaluate each central cell's pressure with its own geometry.
                const double pressure=.5*(g.pressure((n-1)/2,f.area[(n-1)/2])+g.pressure(n/2,f.area[n/2]));
                out<<','<<pressure<<','<<Q<<','<<A;
            }
            for(auto& l:loads)out<<','<<l.pc<<','<<l.q;out<<'\n';
        }
    }
    out.close();if(!out)throw std::runtime_error("network CSV write failed");
    std::cout<<std::setprecision(17)<<"cycles="<<cycles<<" steps="<<steps<<" retries="<<rejects<<" Newton_iterations="<<iters<<" accepted_step_network_trials="<<networkTrials<<" max_mass_drift_m3="<<maxDrift<<" max_pressure_residual_pa="<<maxPressure<<'\n';
    if(localFactor>0.)std::cout<<"local_time_factor="<<localFactor<<" microticks="<<localTicks<<" cell_updates="<<cellUpdates<<" all_fast_updates="<<allFastUpdates<<" max_local_mass_m3="<<maxLocalMass<<'\n';
    if(localFactor>0.)std::cout<<"junction_solves="<<junctionSolves<<" junction_reuses="<<junctionReuses<<'\n';
    if(cflProfile) {
        std::ofstream profile(*cflProfile);if(!profile)throw std::runtime_error("cannot open CFL profile");
        profile<<std::setprecision(17)<<"label,cells,initial_limit_s,sampled_min_limit_s\n";
        for(std::size_t k=0;k<cflStart.size();++k)profile<<std::quoted(cflStart[k].label)<<','<<cflStart[k].cells<<','<<cflStart[k].limit<<','<<cflMin[k].limit<<'\n';
        profile.close();if(!profile)throw std::runtime_error("CFL profile write failed");
    }
    if(maxDrift>(strictJunction?1e-14:1e-12)||maxPressure>1e-5)throw std::runtime_error("network ledger failed");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
