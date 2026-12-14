// Compare the real corrected legacy node solve against the candidate scalar
// characteristic solver on identical independently manufactured face inputs.
#include "VesselPlan.h"
#include "StenosisCoupling.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

using namespace eon::cardio1d;
namespace {
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
struct Face {
    Artery& v; bool upstream;
    int cell()const{return upstream?v.M-1:0;}
    int index()const{return upstream?v.M:0;}
    double sign()const{return upstream?1.:-1.;}
    double ref()const{return v.A0Interface[index()];}
    double stiffness()const{return v.betaInterface[index()];}
    // Independent arterial formulas evaluated with the actual native
    // reference geometry and wall coefficients.
    double speed(double a)const{return std::sqrt(stiffness()*std::sqrt(a/ref())/(2*v.rho));}
    double invariant(double a)const{return 4*(speed(a)-v.c0Interface[index()]);}
    double pressure(double a)const{return v.Pext[cell()]+v.Pdiastole+stiffness()*(std::sqrt(a/ref())-1.);}
    double head(double a,double q)const{return pressure(a)+.5*v.rho*std::pow(q/a,2);}
    double areaHat()const{return upstream?v.cellAr_hat[cell()]:v.cellAl_hat[cell()];}
    double flowHat()const{return upstream?v.cellQr_hat[cell()]:v.cellQl_hat[cell()];}
    void manufacture(double a,double q,double factor)const{
        const double w=sign()*q/a+invariant(a);
        const double ai=a*factor,qi=sign()*ai*(w-invariant(ai));
        check(std::abs(qi/ai)<speed(ai),"manufactured interior is not subcritical");
        if(upstream){v.cellAr_hat[cell()]=ai;v.cellQr_hat[cell()]=qi;}
        else{v.cellAl_hat[cell()]=ai;v.cellQl_hat[cell()]=qi;}
    }
    PortSample resolve(double outward)const{
        const int f=index(),c=cell();
        return solvePort(upstream?End::outlet:End::inlet,Control::outflow,outward,
            areaHat(),flowHat(),v.rho,
            [&](double a){return v.characteristic(a,f);},
            [&](double a){return v.getWaveSpeed(a,v.A0Interface[f],v.betaInterface[f],v.rho);},
            [&](double a){return v.getPressure(a,v.A0Interface[f],v.betaInterface[f],v.Pext[c],v.Pdiastole);},
            [&](double p){return v.getAfromP(p,v.A0Interface[f],v.betaInterface[f],v.Pext[c],v.Pdiastole);});
    }
};
void run(std::ostream& out,int geometry,double severity){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 0.2, Ccfl: 0.2}
network:
  - {label: upstream, sn: 1, tn: 2, L: 0.03, M: 12, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., stenosis: true, Ls: 0.006}
  - {label: downstream, sn: 2, tn: 3, L: 0.03, M: 12, R0: 0.0025, E: 900000., h0: 0.00025, Pd: 0., Pext: 0.}
)");
    cfg["network"][0]["stenosis rate"]=severity;
    if(geometry==1){cfg["network"][1]["R0"]=.004;cfg["network"][1]["E"]=500000.;}
    VesselPlan plan(cfg);std::vector<NetNode> nodes;
    makeTopology(cfg["network"],nodes);setJunctionsType(cfg,nodes);
    check(nodes.size()==3&&nodes[1].boundaryType==NodeBase::STENOSIS,"wrong native topology");
    auto& n=nodes[1];
    auto& p=*plan.view().at(0);auto& d=*plan.view().at(1);
    const Face u{p,true},v{d,false};
    const StenosisLaw law{n.coef1,n.coef2,n.coef3};
    const double au=(geometry==0?.92:1.08)*u.ref(),ad=(geometry==0?1.08:.92)*v.ref();
    for(double q:{-4e-6,-1e-6,0.,1e-6,4e-6})
      for(double old:{-2e-6,0.,2e-6})
        for(double dt:{2e-4,.01})
          for(int perturb:{0,1}){
        p.Pext[u.cell()]=0.;d.Pext[v.cell()]=8000.;
        const double loss=law.linear*q+law.quadratic*std::copysign(q*q,q)+law.inertial*(q-old)/dt;
        p.Pext[u.cell()]=loss-u.head(au,q)+v.head(ad,q);
        u.manufacture(au,q,perturb==0?.97:1.04);
        v.manufacture(ad,q,perturb==0?1.04:.97);
        const double ai=u.areaHat(),bi=v.areaHat(),qi=u.flowHat(),ri=v.flowHat();
        n.Qold=old;
        // The new solver is deliberately called first, and may not publish
        // face state or overwrite the native inertial history.
        p.QMStar=-11.;p.AMStar=12.;d.Q0Star=-13.;d.A0Star=14.;
        const auto s=solveStenosisCharacteristic(law,p.rho,old,dt,
            [&](double f){return u.resolve(f);},[&](double f){return v.resolve(f);});
        check(n.Qold==old&&p.QMStar==-11.&&p.AMStar==12.&&d.Q0Star==-13.&&d.A0Star==14.,
              "candidate changed caller state");
        solveStenosis(p,d,n,dt,2);
        check(n.Qold==p.QMStar,"native history did not follow published flow");
        check(u.areaHat()==ai&&v.areaHat()==bi&&u.flowHat()==qi&&v.flowHat()==ri,
              "solver modified reconstructed inputs");
        out<<geometry<<','<<severity<<','<<q<<','<<old<<','<<dt<<','<<perturb<<','
           <<au<<','<<ad<<','<<u.ref()<<','<<v.ref()<<','<<u.stiffness()<<','<<v.stiffness()<<','
           <<p.c0Interface[u.index()]<<','<<d.c0Interface[v.index()]<<','
           <<p.Pext[u.cell()]+p.Pdiastole<<','<<d.Pext[v.cell()]+d.Pdiastole<<','
           <<p.rho<<','<<law.linear<<','<<law.quadratic<<','<<law.inertial<<','
           <<ai<<','<<bi<<','<<qi<<','<<ri<<','
           <<p.QMStar<<','<<d.Q0Star<<','<<p.AMStar<<','<<d.A0Star<<','<<n.Qold<<','
           <<s.flow<<','<<s.upstream.outflow<<','<<s.downstream.outflow<<','
           <<s.upstream.area<<','<<s.downstream.area<<','<<s.headDrop<<','<<s.residual<<','
           <<s.residualDerivative<<','<<s.dissipatedWork<<','<<s.storageChange<<','<<s.backwardEulerDefect<<'\n';
        check(bool(out),"receipt write failed");
    }
}
}
int main(int argc,char** argv)try{
    check(argc==2,"usage: stenosis-equivalence receipt.csv");
    std::ofstream out(argv[1]);check(bool(out),"cannot open receipt");
    out<<std::setprecision(17)
       <<"geometry,severity,q_target,q_old,dt,perturb,a_target,b_target,a_ref,b_ref,beta_up,beta_down,c0_up,c0_down,base_up,base_down,rho,k1,k2,k3,a_hat,b_hat,q_hat,r_hat,native_q,native_r,native_a,native_b,native_history,new_q,new_up,new_down,new_a,new_b,new_head,new_residual,new_tangent,new_diss,new_storage,new_be_defect\n";
    for(int geometry:{0,1})for(double severity:{0.,.5,.8})run(out,geometry,severity);
    out.close();check(bool(out),"receipt close failed");
    std::cout<<"360 paired native/characteristic states recorded\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
