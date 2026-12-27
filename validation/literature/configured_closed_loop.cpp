// LITVAL-10/12–15: native configured closed loop, not a built-in paper claim.
// Both physical kernels run; every accepted exchange is written for external audit.
#include <eoncardio1d/RK4Coupling.hpp>
#include <eoncardio1d/CycleMonitor.hpp>
#include <eoncardio1d/TimeGrid.hpp>
#include <yaml-cpp/yaml.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <tuple>
#include <algorithm>
using namespace eon::cardio1d;
namespace fs=std::filesystem;
namespace {
void label(const std::string& s) {
    if(s.empty()||s.find_first_of(",\r\n")!=std::string::npos)throw std::invalid_argument("invalid CSV label");
}
}
int main(int argc,char** argv) try {
    if(argc!=3&&argc!=4)throw std::invalid_argument("usage: literature-configured-closed-loop CASE.yaml NEW_OUTPUT_DIR [smoke]");
    const bool smoke=argc==4&&std::string(argv[3])=="smoke";
    if(argc==4&&!smoke)throw std::invalid_argument("unknown mode");
    const fs::path file=argv[1],root=file.parent_path(),output=argv[2];
    const auto setup=YAML::LoadFile(file.string());
    auto yaml=YAML::LoadFile((root/setup["one_d"].as<std::string>()).string());
    auto c=eon::cardio::load_config(root/setup["zero_d"].as<std::string>());
    const double period=60./c.hr,cap=setup["max_macro_dt_s"].as<double>(),
        cap0=setup["max_0d_dt_s"].as<double>();
    PressureInterface solver;
    const auto method=setup["interface_solver"] ? setup["interface_solver"].as<std::string>() : "newton";
    if(method=="broyden") solver.method=PressureMethod::broyden;
    else if(method!="newton") throw std::invalid_argument("expected newton or broyden interface solver");
    const int phases=setup["phases"].as<int>(),cycles=smoke?1:setup["max_cycles"].as<int>();
    if(!std::isfinite(period)||period<=0||!std::isfinite(cap)||cap<=0||
       !std::isfinite(cap0)||cap0<=0||phases<20||phases>1000||cycles<1||cycles>200)
        throw std::invalid_argument("invalid calculation controls");
    if(std::abs(yaml["solver"]["Period"].as<double>()-period)>1e-12)
        throw std::invalid_argument("0D and 1D period mismatch");
    std::vector<PressureBinding> bindings;
    for(const auto& b:setup["bindings"])bindings.push_back({b["node1d"].as<std::size_t>(),b["node0d"].as<std::string>()});
    CoupledNetwork one(yaml);Cardio0DRK4Bridge zero(c,one.ports(),bindings,cap0);
    if(!fs::create_directory(output))throw std::runtime_error("output must be a new directory");
    fs::copy_file(file,output/"case.yaml");
    fs::copy_file(root/setup["zero_d"].as<std::string>(),output/"zero-d.yaml");
    fs::copy_file(root/setup["one_d"].as<std::string>(),output/"one-d.yaml");
    const auto state=[&](){
        Vector values,floors;std::vector<std::string> columns;
        auto append=[&](const Vector& v,double scale,const std::string& prefix){
            for(std::size_t j=0;j<v.size();++j){columns.push_back(prefix+std::to_string(j));values.push_back(v[j]);floors.push_back(scale);}
        };
        const auto& s=zero.state();
        for(std::size_t j=0;j<c.nodes.size();++j){
            label(c.nodes[j].name);
            columns.push_back("p0_"+c.nodes[j].name);values.push_back(pressureToSI(s.p.at(j)));floors.push_back(133.322);
            columns.push_back("v0_"+c.nodes[j].name);values.push_back(1e-6*s.v.at(j));floors.push_back(1e-6);
        }
        for(std::size_t j=0;j<c.branches.size();++j){
            label(c.branches[j].name);columns.push_back("q0_"+c.branches[j].name);
            values.push_back(flowToSI(s.q.at(j)));floors.push_back(1e-6);
        }
        append(s.motion,.01,"motion_");
        append(s.ppc,1.,"ppc_mmHg_");
        for(const auto& v:one.committedFields()){
            label(v.label);
            append(v.area,1e-8,"a1_"+v.label+"_");
            append(v.flow,1e-8,"q1_"+v.label+"_");
            append(v.previousArea,1e-8,"history1_"+v.label+"_");
            append(v.staticPressurePa,133.322,"p1_"+v.label+"_");
        }
        return std::tuple{std::move(values),std::move(floors),std::move(columns)};
    };
    const auto [initialValues,floors,columns]=state();
    CycleMonitor monitor(0.,period,phases,floors,1e-3,5,2);
    std::ofstream step(output/"steps.csv"),phase(output/"phases.csv"),scale(output/"scales.csv"),status(output/"cycles.csv");
    if(!step||!phase||!scale||!status)throw std::runtime_error("evidence open failed");
    for(auto* f:{&step,&phase,&scale,&status})*f<<std::setprecision(17);
    step<<"t0,t1,dt,v1_before,v1_after,v0_before,v0_after,rejected,n1,n0,iterations,evaluations,jacobians,backtracks,reused,fallback";
    for(const auto& p:one.ports())step<<",p_"<<p.node<<",dv1_"<<p.node<<",dv0_"<<p.node<<",w1_"<<p.node<<",w0_"<<p.node;
    step<<'\n';
    phase<<"cycle,phase,t";
    for(const auto& col:columns)phase<<','<<col;phase<<'\n';
    scale<<"channel,floor\n";for(std::size_t j=0;j<columns.size();++j)scale<<columns[j]<<','<<floors[j]<<'\n';
    status<<"cycle,relative_error,stable,converged\n";
    const double initial=one.volume()+zero.volume();
    Vector guess=zero.portPressures(),ps,qs(guess.size(),1e-4);
    for(double p:guess)ps.push_back(std::max(1000.,std::abs(p)));
    bool converged=false;std::size_t completed=0,accepted=0,phaseIndex=0;
    for(int cidx=0;cidx<cycles&&!converged;++cidx)for(int j=1;j<=phases;++j){
        if(j==1) solver.reset(); // independent finite-difference start each beat
        const double target=monitor.nextTime();
        while(one.time()<target){
            const double t=one.time();
            const double dt=stepToPhase(t,target,std::min(cap,1.2*one.maxDt()));
            const auto res=advancePressureClosedLoopAdaptive(one,zero,dt,guess,ps,qs,
                RetryPolicy{std::min(1e-12,dt),.5,20},.5,1e-9,1e-12,&solver);
            const auto& a=res.result.distributed;const auto& b=res.result.lumped;
            guess=res.result.nonlinear.x;
            step<<t<<','<<one.time()<<','<<res.acceptedDt<<','<<a.volumeBefore<<','<<a.volumeAfter<<','<<b.volumeBefore<<','<<b.volumeAfter<<','<<res.rejectedAttempts
                <<','<<a.substeps<<','<<b.substeps<<','<<res.result.nonlinear.iterations
                <<','<<solver.stats.evaluations<<','<<solver.stats.jacobians<<','<<solver.stats.backtracks
                <<','<<solver.stats.reused<<','<<solver.stats.fallbackNewton;
            for(std::size_t k=0;k<guess.size();++k)step<<','<<guess[k]<<','<<a.ports[k].outwardVolume<<','<<b.portInwardVolume[k]<<','<<a.ports[k].outwardPressureWork<<','<<b.portInwardPressureWork[k];
            step<<'\n';
            if(++accepted>3000000||one.time()!=zero.time()||std::abs(one.volume()+zero.volume()-initial)>1e-10)
                throw std::runtime_error("clock, inventory or work budget failed");
        }
        auto [v,unused,labels]=state();if(labels!=columns)throw std::logic_error("state layout changed");
        phase<<cidx+1<<','<<double(j)/phases<<','<<target;for(double x:v)phase<<','<<x;phase<<'\n';
        ++phaseIndex;
        if(auto s=monitor.observe(one.time(),v)){
            completed=s->cycles;converged=s->converged;
            status<<s->cycles<<',';if(s->error)status<<*s->error;
            status<<','<<s->stableCycles<<','<<s->converged<<'\n';
            status.flush();phase.flush();step.flush();
            std::cout<<"cycle="<<completed<<" converged="<<converged<<std::endl;
        }
    }
    for(auto* f:{&step,&phase,&scale,&status}){f->close();if(!*f)throw std::runtime_error("evidence write failed");}
    std::cout<<"steps="<<accepted<<" samples="<<phaseIndex<<" cycles="<<completed<<" periodic="<<converged<<" smoke="<<smoke<<'\n';
    return smoke||converged?0:2;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
