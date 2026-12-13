#include "eoncardio1d/WaveformCoupling.hpp"
#include "eoncardio1d/CycleMonitor.hpp"
#include <yaml-cpp/yaml.h>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;
// Synthetic distributed circuit with the upstream Mynard chamber/valve laws.
// Parameters of the heart are from EONCardio0D examples/mynard.yaml at
// 01d285332ca03dda19558f3aeb7b230e3ce13f57; network/load is synthetic.
Config circuit() {
    Config c;c.rk4=true;c.hr=75.;
    auto heart=[&](const char* name,double ep,double ea,double v0,double v,double start,
                   double t1,double t2,double m1,double m2,double ks,double kappa,double mu){
        Node n;n.name=name;n.activation=Activation::mynard;n.ep=ep;n.ea=ea;n.v0=v0;n.vinit=v;
        n.start=start;n.tau1=t1;n.tau2=t2;n.m1=m1;n.m2=m2;n.ks=ks;n.kappa=kappa;n.mu_av=mu;
        c.nodes.push_back(n);
    };
    heart("LA",.09,.04,3,71,.65,.042,.138,1.99,11.2,.00025,2,.033);
    heart("LV",.07,2.73,10,136,0,.215,.362,1.32,21.9,.0005,6,0);
    heart("RA",.045,.045,7,67,.65,.042,.138,1.99,11.2,.0005,2,.050);
    heart("RV",.035,.415,40,172,0,.215,.362,1.32,21.9,.001,6,0);
    c.hearts.push_back({"Heart","LA","LV","RA","RV",.5,641,40,222});
    auto storage=[&](const char* name,double C,double p){Node n;n.name=name;n.ep=1/C;n.vinit=C*p;c.nodes.push_back(n);};
    storage("SA",1.7,80);storage("BED",2.,80);storage("SV",146,5);storage("PA",6.7,11);storage("PV",15.8,10);
    auto pressure=[&](const char* name,double p){Node n;n.name=name;n.activation=Activation::pressure;n.pext=p;c.nodes.push_back(n);};
    pressure("Ain",80);pressure("Aout",80);pressure("Vin",5);pressure("Vout",5);
    auto valve=[&](const char* name,const char* a,const char* b,double area,double len,double kvo,double kvc){
        Branch e;e.name=name;e.from=a;e.to=b;e.dynamic_valve=MynardValve{area,0,len,kvo,kvc,1.06,0};c.branches.push_back(e);
    };
    valve("MV","LA","LV",5.1,2,.02,.04);valve("AV","LV","SA",4.9,1,.02,.02);
    valve("TV","RA","RV",6.,2,.03,.04);valve("PValve","RV","PA",5.7,1.5,.02,.02);
    auto resistor=[&](const char* name,const char* a,const char* b,double r){Branch e;e.name=name;e.from=a;e.to=b;e.r=r;c.branches.push_back(e);};
    resistor("lung","PA","PV",.05);resistor("pulmonary_return","PV","LA",.01);
    resistor("arterial_in","SA","Ain",.05);resistor("arterial_out","Aout","BED",.05);
    resistor("micro","BED","SV",.89);resistor("venous_in","SV","Vin",.01);resistor("venous_out","Vout","RA",.01);
    return c;
}
int main(int argc,char** argv) try {
    double stop=.8,cap=2e-4;std::string csv;bool parallel=false,requirePeriodic=false,waveform=false,krylov=false;
    for(int i=1;i<argc;++i){const std::string a=argv[i];
        if(a=="--csv"&&i+1<argc)csv=argv[++i];
        else if(a=="--time"&&i+1<argc)stop=std::stod(argv[++i]);
        else if(a=="--cycles"&&i+1<argc){
            const auto n=std::stoll(argv[++i]);if(n<=0)throw std::invalid_argument("positive cycle count required");
            stop=static_cast<double>(static_cast<long double>(.8)*n);
        }
        else if(a=="--dt"&&i+1<argc)cap=std::stod(argv[++i]);
        else if(a=="--parallel")parallel=true;
        else if(a=="--waveform")waveform=true;
        else if(a=="--krylov"){krylov=true;waveform=true;}
        else if(a=="--require-periodic")requirePeriodic=true;
        else throw std::invalid_argument("unknown RK4 closed-loop option");
    }
    if(!std::isfinite(stop)||stop<=0||!std::isfinite(cap)||cap<=0)throw std::invalid_argument("invalid time controls");
#ifndef _OPENMP
    if(parallel)throw std::invalid_argument("requires OpenMP build");
#endif
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.2, M: 20, R0: 0.012, E: 700000, h0: 0.0012, Pd: 10665.7909932, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.2, M: 20, R0: 0.015, E: 70000, h0: 0.002, Pd: 0, Pinit: 666.611937075, vesselType: vein, inlet: external, outletType: external}
)");
    cfg["solver"]["couplingParallel"]=parallel;
    CoupledNetwork one(cfg);
    Cardio0DRK4Bridge zero(circuit(),one.ports(),{{1,"Ain"},{2,"Aout"},{3,"Vin"},{4,"Vout"}},std::min(4e-5,cap/4));
    Vector guess=zero.portPressures();const Vector ps{1e4,1e4,1e3,1e3},qs(4,1e-4);
    PressureWaveform waveGuess{guess,Vector(4,0.)};
    const double initial=one.volume()+zero.volume();
    // Include all 1D cell A/Q and viscoelastic history, not just terminal
    // pressure waveforms; 0D chamber, branch, valve and pericardial states.
    auto phaseState=[&](){
        Vector values,floors;
        auto append=[&](const Vector& v,double floor){values.insert(values.end(),v.begin(),v.end());floors.insert(floors.end(),v.size(),floor);};
        for(const auto& vessel:one.committedFields()){append(vessel.area,1e-8);append(vessel.flow,1e-8);append(vessel.previousArea,1e-8);}
        const auto& s=zero.state();append(s.p,1.);append(s.v,1.);append(s.q,1.);append(s.motion,.01);append(s.ppc,1.);
        return std::pair{std::move(values),std::move(floors)};
    };
    CycleMonitor monitor(0.,.8,40,phaseState().second,1e-3,3,2);
    std::optional<CycleStatus> lastCycle;
    std::ofstream out;
    if(!csv.empty()){
        out.open(csv);if(!out)throw std::runtime_error("cannot open CSV");
        out<<std::setprecision(17)<<"t0,t1,dt,v1_before,v1_after,v0_before,v0_after,n1,n0,iterations,rejected";
        for(int k=0;k<4;++k)out<<",pc"<<k<<",p1"<<k<<",dv1_"<<k<<",dv0_"<<k<<",work1_"<<k<<",chamber_p"<<k<<",chamber_v"<<k<<",valve_q"<<k<<",valve_z"<<k;
        if(waveform)for(int k=0;k<4;++k)out<<",amplitude"<<k<<",moment1_"<<k<<",moment0_"<<k<<",work0_"<<k;
        out<<'\n';
    }
    double maxMoment=0.;
    std::size_t evaluations=0,linearIterations=0;const KrylovOptions krylovOptions{};
    double drift=0,fluxError=0,workError=0;std::size_t steps=0,n1=0,n0=0,rejected=0;
    Vector minOpening(4,1.),maxOpening(4,0.);
    while(one.time()<stop&&steps<500000){
        const double t=one.time(),target=std::min(stop,monitor.nextTime());
        const double remaining=target-t,limit=std::min(cap,1.2*one.maxDt());
        // Land on phase/final endpoints instead of leaving a roundoff-sized
        // tail that cannot be subdivided into representable waveform steps.
        const double eps=8*std::numeric_limits<double>::epsilon()*std::max(std::abs(t),std::abs(target));
        const double h=remaining<=limit+eps?remaining:limit;
        const auto policy=RetryPolicy{std::min(1e-12,h),.5,20};
        AdaptiveResult<PressureCoupledStep> r;
        if(waveform){
            auto w=advanceWaveformClosedLoopAdaptive(one,zero,h,waveGuess,ps,qs,policy,.5,1e-9,1e-12,4,krylov?&krylovOptions:nullptr);
            maxMoment=std::max(maxMoment,w.result.maxMomentResidual);
            evaluations+=w.result.evaluations;linearIterations+=w.result.linearIterations;
            waveGuess=w.result.waveform;guess=waveGuess.center;
            r={std::move(w.result.step),w.acceptedDt,w.rejectedAttempts};
        }else{
            r=advancePressureClosedLoopAdaptive(one,zero,h,guess,ps,qs,policy,.5,1e-9,1e-12);
            guess=r.result.nonlinear.x;
        }
        const auto& s=r.result;
        ++steps;n1+=s.distributed.substeps;n0+=s.lumped.substeps;rejected+=r.rejectedAttempts;
        drift=std::max(drift,std::abs(one.volume()+zero.volume()-initial));workError=std::max(workError,s.pressureWorkResidual);
        if(out.is_open())out<<t<<','<<one.time()<<','<<r.acceptedDt<<','<<s.distributed.volumeBefore<<','<<s.distributed.volumeAfter<<','<<s.lumped.volumeBefore<<','<<s.lumped.volumeAfter<<','<<s.distributed.substeps<<','<<s.lumped.substeps<<','<<s.nonlinear.iterations<<','<<r.rejectedAttempts;
        for(std::size_t k=0;k<4;++k){const auto& p=s.distributed.ports[k];
            fluxError=std::max(fluxError,std::abs(p.outwardVolume-s.lumped.portInwardVolume[k]));
            const double z=zero.state().motion.at(k);minOpening[k]=std::min(minOpening[k],z);maxOpening[k]=std::max(maxOpening[k],z);
            if(out.is_open())out<<','<<guess[k]<<','<<p.meanPressure<<','<<p.outwardVolume<<','<<s.lumped.portInwardVolume[k]<<','<<p.outwardPressureWork<<','<<zero.state().p[k]<<','<<zero.state().v[k]<<','<<zero.state().q[k]<<','<<z;
        }
        if(out.is_open()&&waveform)for(std::size_t k=0;k<4;++k)out<<','<<waveGuess.amplitude[k]<<','<<s.distributed.ports[k].outwardMoment<<','<<s.lumped.portInwardMoment[k]<<','<<s.lumped.portInwardPressureWork[k];
        if(out.is_open())out<<'\n';
        if(one.time()!=zero.time()||drift>1e-12||fluxError>1e-14||workError>1e-9)throw std::runtime_error("closed-loop exchange audit failed");
        if(one.time()==monitor.nextTime())if(auto status=monitor.observe(one.time(),phaseState().first)){
            lastCycle=status;
            std::cout<<"cycle "<<status->cycles<<" error=";
            if(status->error)std::cout<<std::setprecision(10)<<*status->error;else std::cout<<"unavailable";
            std::cout<<" worst_channel="<<status->worstChannel<<" stable="<<status->stableCycles<<" converged="<<status->converged<<std::endl;
            if(requirePeriodic&&status->converged)break;
        }
    }
    if((one.time()!=stop&&!(requirePeriodic&&lastCycle&&lastCycle->converged))||n0<steps)throw std::runtime_error("incomplete RK4 closed loop");
    if(stop>=.8)for(std::size_t k=0;k<4;++k)if(maxOpening[k]-minOpening[k]<.1)throw std::runtime_error("dynamic valve did not move");
    if(out.is_open()){out.close();if(!out)throw std::runtime_error("CSV write failed");}
    std::cout<<std::setprecision(14)<<"Mynard RK4 synthetic closed loop: time="<<one.time()<<" steps="<<steps<<" n1="<<n1<<" n0="<<n0<<" rejected="<<rejected<<" max_drift_m3="<<drift<<" max_port_exchange_m3="<<fluxError<<" max_static_work_J="<<workError<<" max_moment_m3="<<maxMoment<<" evaluations="<<evaluations<<" krylov_iterations="<<linearIterations<<'\n';
    for(std::size_t k=0;k<4;++k)std::cout<<"valve "<<k<<" opening ["<<minOpening[k]<<','<<maxOpening[k]<<"]\n";
    if(requirePeriodic&&(!lastCycle||!lastCycle->converged)){std::cerr<<"periodic convergence not reached within requested time\n";return 2;}
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
