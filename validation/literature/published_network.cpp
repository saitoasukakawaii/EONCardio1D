// LITVAL-02–08/11: generic open-loop elastic 1D/RCR benchmark driver.
// The input must be authored from audited published data. No inferred mapping.
#include <eoncardio1d/LoadedNetwork.hpp>
#include "networks/ventricle.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
using namespace eon::cardio1d;
namespace fs=std::filesystem;
int main(int argc,char** argv) try {
    if(argc!=3)throw std::invalid_argument("usage: literature-published-network CASE.yaml NEW_OUTPUT_DIR");
    const fs::path file=argv[1],root=file.parent_path(),out=argv[2];
    const auto spec=YAML::LoadFile(file.string());
    auto cfg=YAML::LoadFile((root/spec["network_yaml"].as<std::string>()).string());
    const double period=cfg["solver"]["Period"].as<double>();
    const int cycles=spec["cycles"].as<int>(),samples=spec["samples_per_cycle"].as<int>();
    const double cfl=spec["cfl_fraction"].as<double>();
    const bool absorbing=spec["boundary"].as<std::string>()=="absorbing";
    const bool lv=spec["reymond_reduced_lv"].as<bool>(false);
    if(lv && (absorbing || std::abs(period-.8)>1e-12))throw std::invalid_argument("reduced LV requires 0.8s and RCR");
    reymond_projection::LV heart;
    if(!std::isfinite(period)||period<=0||cycles<1||cycles>200||samples<20||samples>100000||
       !std::isfinite(cfl)||cfl<=0||cfl>1||(!absorbing&&spec["boundary"].as<std::string>()!="rcr")||
       (absorbing&&cycles!=1))throw std::invalid_argument("invalid benchmark controls");
    std::ifstream source(root/spec["inlet_file"].as<std::string>());
    if(!source)throw std::runtime_error("inlet file missing");
    Vector t,q;double a,b;
    while(source>>a>>b){
        if(!std::isfinite(a)||!std::isfinite(b)||(!t.empty()&&a<=t.back()))throw std::invalid_argument("invalid inlet series");
        t.push_back(a);q.push_back(b);
    }
    if(!source.eof()||t.size()<2||t.front()!=0||std::abs(t.back()-period)>1e-12||
       (cycles>1&&std::abs(q.front()-q.back())>1e-12))throw std::invalid_argument("inlet does not cover declared interval");
    const auto inflow=[&](double time){
        const double phase=cycles==1?time:std::fmod(time,period);
        const auto j=std::upper_bound(t.begin(),t.end(),phase)-t.begin();
        if(j==0)return q.front();
        if(j==static_cast<long>(t.size()))return q.back();
        return std::lerp(q[j-1],q[j],(phase-t[j-1])/(t[j]-t[j-1]));
    };
    CoupledNetwork net(cfg);
    const auto& ports=net.ports();
    if(std::count_if(ports.begin(),ports.end(),[](const auto& p){return p.end==End::inlet;})!=1)
        throw std::invalid_argument("exactly one external inlet required");
    std::map<std::size_t,Outlet> map;
    if(!absorbing)for(const auto& x:spec["loads"]){
        TerminalLoad law{x["Rp"].as<double>(),x["Rd"].as<double>(),x["C"].as<double>(),x["Pout"].as<double>()};
        law.validate();const double pc=x["Pc_initial"].as<double>();
        if(!std::isfinite(pc)||!map.emplace(x["node"].as<std::size_t>(),Outlet{law,pc,0.}).second)
            throw std::invalid_argument("bad or duplicate terminal state");
    }
    std::vector<Outlet> loads;std::vector<std::size_t> outletIds;
    for(const auto& p:ports)if(p.end==End::outlet){
        outletIds.push_back(p.node);
        if(!absorbing){loads.push_back(map.at(p.node));map.erase(p.node);}
    }
    if(!map.empty()||outletIds.empty()||(absorbing&&outletIds.size()!=1))
        throw std::invalid_argument("unmapped terminal");
    struct Site{std::string label,vessel;double x;};
    std::vector<Site> sites;std::set<std::string> names;
    for(const auto& x:spec["sites"]){
        Site site{x["name"].as<std::string>(),x["vessel"].as<std::string>(),x["location_m"].as<double>()};
        if(site.label.empty()||site.label.find_first_of(",\n\r")!=std::string::npos||
           !std::isfinite(site.x)||!names.insert(site.label).second)
            throw std::invalid_argument("invalid observation site");
        sites.push_back(site);
    }
    if(sites.empty())throw std::invalid_argument("empty observation list");
    if(!fs::create_directory(out))throw std::runtime_error("output directory must be new");
    fs::copy_file(file,out/"case.yaml");
    fs::copy_file(root/spec["network_yaml"].as<std::string>(),out/"network.yaml");
    fs::copy_file(root/spec["inlet_file"].as<std::string>(),out/"inflow.dat");
    std::ofstream csv(out/"waveforms.csv");
    if(!csv)throw std::runtime_error("cannot open evidence");
    csv<<std::setprecision(17)<<"cycle,phase_s,t_s,volume_1d,load_storage,cumulative_in,cumulative_distal";
    for(const auto& x:sites)csv<<','<<x.label<<"_P,"<<x.label<<"_Q,"<<x.label<<"_A";
    for(auto id:outletIds)if(!absorbing)csv<<",pc_"<<id;
    csv<<'\n';
    const auto storage=[&]{long double s=0.;for(const auto& l:loads)s+=l.law.compliance*(l.pc-l.law.reservoir);return s;};
    const long double initial=net.volume()+storage();long double vin=0.,vout=0.;
    double maxDrift=0.,maxPressure=0.;
    const auto record=[&](int cycle,double phase){
        csv<<cycle<<','<<phase<<','<<net.time()<<','<<net.volume()<<','<<double(storage())<<','<<double(vin)<<','<<double(vout);
        const auto fields=net.committedFields();
        for(const auto& s:sites){
            const auto v=std::find_if(fields.begin(),fields.end(),[&](const auto& f){return f.label==s.vessel;});
            if(v==fields.end()||v->positionM.size()<2||v->staticPressurePa.size()!=v->positionM.size())
                throw std::invalid_argument("site needs elastic vessel and physical cell centers");
            // Only interpolate between physical cell centers. A boundary flux
            // face is a different measurement and is deliberately not relabeled
            // as an endpoint nodal solution or extrapolated.
            if(s.x<v->positionM.front()||s.x>v->positionM.back())
                throw std::invalid_argument("site outside cell-center interval; refine or implement matching endpoint observation");
            const auto j=std::lower_bound(v->positionM.begin(),v->positionM.end(),s.x)-v->positionM.begin();
            auto at=[&](const Vector& y){
                if(v->positionM[j]==s.x)return y[j];
                return std::lerp(y[j-1],y[j],(s.x-v->positionM[j-1])/(v->positionM[j]-v->positionM[j-1]));
            };
            csv<<','<<at(v->staticPressurePa)<<','<<at(v->flow)<<','<<at(v->area);
        }
        for(const auto& l:loads)csv<<','<<l.pc;csv<<'\n';
    };
    std::size_t steps=0;
    for(int cycle=1;cycle<=cycles;++cycle){
        record(cycle,0.);
        for(int sample=1;sample<=samples;++sample){
            const double phase=period*sample/samples,target=period*(cycle-1)+phase;
            while(net.time()<target){
                const double time=net.time(),h=std::min(cfl*net.maxDt(),target-time);
                if(time+h<=time||++steps>20000000)throw std::runtime_error("step budget or representability");
                const double input=inflow(time+.5*h);
                if(absorbing){
                    std::vector<PortCommand> commands;
                    for(const auto& p:ports)commands.push_back({p.node,p.end==End::inlet?Control::outflow:Control::absorbing,
                       p.end==End::inlet?-input:spec["absorbing_pressure_pa"].as<double>()});
                    const auto s=net.trialStep(h,commands);
                    for(std::size_t i=0;i<ports.size();++i)
                        if(ports[i].end==End::inlet)vin-=s.ports[i].outwardVolume;else vout+=s.ports[i].outwardVolume;
                    net.commit();
                }else{
                    const auto s=lv?heart.advance(net,loads,h):advanceLoadedNetworkDirect(net,loads,h,input);
                    std::size_t k=0;
                    for(std::size_t i=0;i<ports.size();++i)
                        if(ports[i].end==End::inlet)vin-=s.step.ports[i].outwardVolume;
                        else {vout+=s.loads[k].distalVolume;maxPressure=std::max(maxPressure,std::abs(s.step.ports[i].meanPressure-s.loads[k++].pressure));}
                }
                maxDrift=std::max(maxDrift,double(std::abs(net.volume()+storage()-initial-vin+vout)));
            }
            record(cycle,phase);
        }
    }
    csv.close();if(!csv)throw std::runtime_error("evidence write failed");
    std::cout<<std::setprecision(17)<<"steps="<<steps<<" initial_volume_m3="<<double(initial)<<" max_mass_m3="<<maxDrift
             <<" max_pressure_residual_pa="<<maxPressure<<'\n';
    if(maxDrift>1e-12||maxPressure>1e-5)throw std::runtime_error("published case numerical ledger failed");
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
