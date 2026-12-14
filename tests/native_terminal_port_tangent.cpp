// Direct native port solve and Artery::RHS boundary flux comparison.
#include "VesselPlan.h"
#include "eoncardio1d/TerminalPortTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
using Six=std::array<double,6>;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int cases=0;double value=0.,direction=0.;};
void near(double a,double b,double scale,double tol,double& worst,const char* why){
    const double e=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(e)||e>tol){std::cerr<<std::setprecision(17)<<why<<" actual="<<a<<" expected="<<b<<" scaled_error="<<e<<'\n';throw std::runtime_error(why);}
    worst=std::max(worst,e);
}
void run(bool venous,Stats& stats){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.02, M: 2, Rp: 0.003, Rd: 0.0025, E: 700000., h0: 0.00025, Pd: 10000., Pext: 400.}
)");
    auto node=cfg["network"][0];
    if(venous){node["vesselType"]="vein";node.remove("E");node["K"]=40.;node["Pd"]=0.;}
    VesselPlan plan(cfg);auto& v=*plan.view().at(0);Workspace work(v.M);
    check(v.M==2&&v.isVein()==venous,"native material fixture");
    for(auto end:{End::inlet,End::outlet}){
        const int f=end==End::inlet?0:v.M,k=end==End::inlet?0:v.M-1;
        const double s=axialSign(end);
        const FaceMaterial m{v.A0Interface[f],v.betaInterface[f],v.rho,venous?WallKind::vein:WallKind::artery};
        const double offset=v.Pext[k]+(venous?0.:v.Pdiastole);
        const auto speed=[&](double a){return v.getWaveSpeed(a,m.a0,m.beta,m.rho);};
        const auto invariant=[&](double a){return v.characteristic(a,f);};
        const auto pressure=[&](double a){return v.getPressure(a,m.a0,m.beta,v.Pext[k],v.Pdiastole);};
        const auto inverse=[&](double p){return v.getAfromP(p,m.a0,m.beta,v.Pext[k],v.Pdiastole);};
        for(double ratio:{.45,.85,1.15})for(double fraction:{-.35,0.,.35})
          for(int mode=0;mode<4;++mode)for(bool varyCommand:{false,true}){
            const double a=ratio*m.a0,c=speed(a),u=fraction*c,ai=1.025*a;
            const double ui=u+invariant(a)-invariant(ai);
            const FaceDirection x{ai,s*ai*ui,.05*ai,-.08*ai*speed(ai)};
            const auto inverseI=[&](double i){
                if(venous)return vein::areaFromInvariant(i,m.a0,m.beta,m.rho);
                return v.getAfromC(v.c0Interface[f]+.25*i,m.a0,m.beta,m.rho);
            };
            const auto ctrl=mode==0?Control::absorbing:Control::impedance;
            const double z=mode<2?0.:(mode==2?.25:4.)*m.rho*c/a;
            const double cmd=mode==0?pressure(inverseI(invariant(a)-u)):pressure(a)-z*a*u;
            const double dc=varyCommand?.035*m.rho*c*c:0.,dz=varyCommand?.15*z:0.;
            const TerminalCommandDirection command{ctrl,cmd,dc,z,dz};
            const auto native=[&](double t){
                return ctrl==Control::impedance?
                    solveImpedancePort(end,cmd+t*dc,z+t*dz,x.area+t*x.dArea,x.flow+t*x.dFlow,m.rho,invariant,speed,pressure):
                    solveAbsorbingPort(end,cmd+t*dc,x.area+t*x.dArea,x.flow+t*x.dFlow,m.rho,invariant,speed,pressure,inverse,inverseI);
            };
            const auto center=native(0.);
            const auto lin=linearizeTerminalPortSample(end,command,x,m,offset,center);
            const auto fresh=solveTerminalPortDirection(end,command,x,m,offset);
            const auto boundaryFlux=[&](const PortSample& sample){
                // Keep all other faces at rest. Only the selected boundary
                // sample is perturbed; extract the actual RHS flux buffer.
                for(int j=0;j<v.M;++j){
                    v.Aold[j]=v.A0[j];v.Qold[j]=0.;v.deltaA[j]=v.deltaQ[j]=0.;
                    v.cellAl_hat[j]=v.A0Interface[j];v.cellAr_hat[j]=v.A0Interface[j+1];
                    v.cellQl_hat[j]=v.cellQr_hat[j]=0.;
                }
                v.A0Star=v.A0Interface[0];v.AMStar=v.A0Interface[v.M];v.Q0Star=v.QMStar=0.;
                if(end==End::inlet){v.A0Star=sample.area;v.Q0Star=s*sample.outflow;}
                else{v.AMStar=sample.area;v.QMStar=s*sample.outflow;}
                v.RHS(v.Qold,v.Aold,0.,0,work.euler);
                return Six{sample.area,sample.pressure,sample.outflow,sample.waveSpeed,
                    work.euler.fluxA[f],work.euler.fluxQ[f]};
            };
            const Six value{lin.face.area,lin.sample.pressure,lin.sample.outflow,lin.sample.waveSpeed,lin.flux.area,lin.flux.momentum};
            const Six d{lin.face.dArea,lin.dPressure,lin.dOutflow,lin.dWaveSpeed,lin.flux.dArea,lin.flux.dMomentum};
            const Six fd{fresh.face.dArea,fresh.dPressure,fresh.dOutflow,fresh.dWaveSpeed,fresh.flux.dArea,fresh.flux.dMomentum};
            const Six scale{a,m.rho*c*c,a*c,c,a*c,a*c*c};
            const auto v0=boundaryFlux(center),p=boundaryFlux(native(1e-3)),n=boundaryFlux(native(-1e-3)),
                       p2=boundaryFlux(native(5e-4)),n2=boundaryFlux(native(-5e-4));
            near(lin.sample.area,a,a,2e-9,stats.value,"native manufactured area");
            near(lin.sample.outflow,a*u,a*c,2e-9,stats.value,"native manufactured outflow");
            for(std::size_t j=0;j<6;++j){
                near(value[j],v0[j],scale[j],2e-9,stats.value,"native boundary primal");
                near(d[j],fd[j],scale[j],2e-9,stats.direction,"native root reuse derivative");
                const double ref=(4*(p2[j]-n2[j])/1e-3-(p[j]-n[j])/2e-3)/3.;
                near(d[j],ref,scale[j],3e-7,stats.direction,"native boundary direction");
            }
            ++stats.cases;
        }
    }
}
}
int main()try{
    Stats s;run(false,s);run(true,s);check(s.cases==288,"native terminal port coverage");
    std::cout<<std::setprecision(12)<<"native terminal port cases="<<s.cases<<" max_scaled_value_error="<<s.value<<" max_scaled_direction_error="<<s.direction<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
