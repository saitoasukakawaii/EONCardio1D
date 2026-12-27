#include "eoncardio1d/WaveformCoupling.hpp"
#include <yaml-cpp/yaml.h>
#include <chrono>
#include <iostream>
#include <iomanip>
using namespace eon::cardio1d;
using namespace eon::cardio;
// Physically coupled synthetic parallel vessel network: many distinct 1D
// tubes connect two common 0D compliant reservoirs through resistive legs.
// This is a scalability/algorithm test, not a physiological anatomy model.
namespace {
void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
struct Result {Vector values;double mass,seconds;std::size_t evals,iterations;};
Result run(int tubes,bool parallel,bool accelerated,bool pressureOnly=false){
    auto yaml=YAML::Load("blood: {rho: 1060, mu: 0.004, sigma: 0.5}\nsolver: {Period: 1.0, Ccfl: 0.5}\n");
    yaml["solver"]["couplingParallel"]=parallel;
    Config c;c.rk4=true;
    auto reservoir=[&](const char* name,double p){Node n;n.name=name;n.ep=1./(2.*tubes);n.vinit=2.*tubes*p;c.nodes.push_back(n);};
    reservoir("supply",84.);reservoir("return",76.);
    std::vector<PressureBinding> bindings;
    for(int j=0;j<tubes;++j){
        auto v=YAML::Load("{L: 0.1, M: 10, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10665.7909932, inlet: external, outletType: external}");
        v["label"]="tube"+std::to_string(j);v["sn"]=2*j+1;v["tn"]=2*j+2;v["R0"]=.003*(1.+.1*std::sin(j));yaml["network"].push_back(v);
        for(int k=0;k<2;++k){const auto id=2*j+k+1;Node n;n.name="port"+std::to_string(id);n.activation=Activation::pressure;n.pext=80.;c.nodes.push_back(n);
            Branch e;e.name="leg"+std::to_string(id);e.from=n.name;e.to=k?"return":"supply";e.r=2.+.05*j;c.branches.push_back(e);bindings.push_back({static_cast<std::size_t>(id),n.name});}
    }
    CoupledNetwork one(yaml);Cardio0DRK4Bridge zero(c,one.ports(),bindings,5e-5);
    check(one.ports().size()==static_cast<std::size_t>(2*tubes),"native port count");
    PressureWaveform p{zero.portPressures(),Vector(one.ports().size(),0.)};
    const Vector ps(p.center.size(),1e4),qs(p.center.size(),1e-5);const double initial=one.volume()+zero.volume();
    const auto start=std::chrono::steady_clock::now();double mass=0;std::size_t evals=0,iterations=0;
    const KrylovOptions options{};
    PressureInterface history;
    history.method=accelerated?PressureMethod::broyden:PressureMethod::newton;
    for(int j=0;j<(pressureOnly?10:3);++j){
        const double dt=std::min(1e-4,one.maxDt());
        if(pressureOnly){
            const auto r=advancePressureClosedLoop(one,zero,dt,p.center,ps,qs,.5,1e-9,1e-12,&history);
            p.center=r.nonlinear.x;evals+=history.stats.evaluations;iterations+=r.nonlinear.iterations;
            check(r.pressureWorkResidual<1e-9 && r.nonlinear.residual<=1e-9,"many-port pressure exchange");
            if(accelerated && j>0) check(history.stats.reused && !history.stats.fallbackNewton,"many-port matrix reuse");
        }else{
            const auto r=advanceWaveformClosedLoop(one,zero,dt,p,ps,qs,.5,1e-9,1e-12,4,accelerated?&options:nullptr);
            p=r.waveform;evals+=r.evaluations;iterations+=r.linearIterations;
            check(r.step.pressureWorkResidual<1e-9&&r.maxMomentResidual<1e-14,"many-port waveform exchange");
        }
        mass=std::max(mass,std::abs(one.volume()+zero.volume()-initial));
        check(one.time()==zero.time(),"many-port clock");
    }
    Vector values=packWaveform(p);
    for(const auto& v:one.committedFields()){values.insert(values.end(),v.area.begin(),v.area.end());values.insert(values.end(),v.flow.begin(),v.flow.end());}
    values.insert(values.end(),zero.state().p.begin(),zero.state().p.end());values.insert(values.end(),zero.state().v.begin(),zero.state().v.end());
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(mass<1e-12,"many-port total volume");return {std::move(values),mass,seconds,evals,iterations};
}
}
int main(int argc,char** argv)try{
    bool parallel=false;int tubes=16;
    for(int i=1;i<argc;++i){const std::string s=argv[i];if(s=="--parallel")parallel=true;else if(s=="--tubes"&&i+1<argc)tubes=std::stoi(argv[++i]);else throw std::invalid_argument("unknown benchmark argument");}
    if(tubes<2||tubes>64)throw std::invalid_argument("tubes must be 2..64");
#ifndef _OPENMP
    if(parallel)throw std::invalid_argument("parallel benchmark requires OpenMP build");
#endif
    const auto newton=run(tubes,parallel,false,true),broyden=run(tubes,parallel,true,true);
    check(newton.values.size()==broyden.values.size(),"pressure state dimensions");
    double pressureError=0.;
    for(std::size_t i=0;i<newton.values.size();++i){
        const double scale=std::max(1e-8,std::abs(newton.values[i]));
        pressureError=std::max(pressureError,std::abs(newton.values[i]-broyden.values[i])/scale);
    }
    check(pressureError<1e-5 && broyden.evals<newton.evals,"many-port pressure equivalence or evaluation count");
    std::cout<<std::setprecision(12)<<"pressure_ports="<<2*tubes<<" newton_evals="<<newton.evals
        <<" broyden_evals="<<broyden.evals<<" max_scaled_difference="<<pressureError
        <<" max_drift_m3="<<std::max(newton.mass,broyden.mass)<<'\n';
    const auto dense=run(tubes,parallel,false),krylov=run(tubes,parallel,true);
    check(dense.values.size()==krylov.values.size(),"different state dimensions");double maxError=0.;
    for(std::size_t i=0;i<dense.values.size();++i){const double scale=std::max(1e-8,std::abs(dense.values[i]));maxError=std::max(maxError,std::abs(dense.values[i]-krylov.values[i])/scale);}
    // Near-zero reconstructed slopes and flows have a small absolute floor;
    // a scaled error here is a regression metric, not a physiologic tolerance.
    check(maxError<1e-3&&krylov.evals<dense.evals,"many-port Krylov equivalence or evaluation count");
    std::cout<<std::setprecision(12)<<"tubes="<<tubes<<" ports="<<2*tubes<<" unknowns="<<4*tubes<<" dense_evals="<<dense.evals<<" krylov_evals="<<krylov.evals<<" linear_iterations="<<krylov.iterations<<" dense_s="<<dense.seconds<<" krylov_s="<<krylov.seconds<<" max_scaled_state_difference="<<maxError<<" max_drift_m3="<<std::max(dense.mass,krylov.mass)<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
