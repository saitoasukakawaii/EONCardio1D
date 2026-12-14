// Compare local tangents with actual production Artery::RHS at predictor dt=0.
// Prescribe reconstructed faces independently to isolate flux/source derivatives.
#include "VesselPlan.h"
#include "eoncardio1d/SpatialTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
using Values=std::array<double,4>;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int cases=0;double valueError=0.,directionError=0.;};
void near(double x,double y,double scale,double tol,double& maxError,const char* why){
    const double e=std::abs(x-y)/std::max({scale,std::abs(x),std::abs(y)});
    if(!std::isfinite(e)||e>tol){std::cerr<<why<<" got="<<x<<" expected="<<y<<" scaled_error="<<e<<'\n';throw std::runtime_error(why);}
    maxError=std::max(maxError,e);
}
void run(int mode,Stats& stats){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.01, M: 2, Rp: 0.003, Rd: 0.0025, E: 700000., h0: 0.00025, Pd: 0., Pext: 0.}
)");
    auto node=cfg["network"][0];
    if(mode==1)node["wellBalancedArtery"]=true;
    if(mode==2){node["vesselType"]="vein";node.remove("E");node["K"]=40.;}
    VesselPlan plan(cfg);auto& v=*plan.view().at(0);
    check(v.M==2&&v.isVein()==(mode==2)&&v.wellBalancedArtery==(mode==1),"native material setup");
    Workspace work(v.M);
    const auto kind=v.isVein()?WallKind::vein:WallKind::artery;
    const auto material=[&](int f){return FaceMaterial{v.A0Interface[f],v.betaInterface[f],v.rho,kind};};
    for(double ratio:{.45,.85,1.12})for(double speedFraction:{-.3,.1,.35})for(bool flip:{false,true}){
        // Face order: left/right of cell 0, left/right of cell 1.
        std::array<FaceDirection,4> face{};std::array<FaceDirection,2> cell{};
        const std::array<double,4> factors{.91,1.13,.82,1.06};
        double cmax=0.,amax=0.;
        for(int j=0;j<4;++j){
            const auto m=material((j+1)/2);const double a=ratio*factors[j]*m.a0;
            const double c=v.getWaveSpeed(a,m.a0,m.beta,m.rho);
            const double u=speedFraction*c*(j%2==0?1.:-.7);
            face[j]={a,a*u,(flip?-1.:1.)*.12*a*(j%2==0?1.:-.7),.09*a*c*(j%2==0?1.:-1.)};
            cmax=std::max(cmax,c);amax=std::max(amax,a);
        }
        for(int j=0;j<2;++j){
            const double a=ratio*v.A0[j];const double c=v.getWaveSpeed(a,v.A0[j],v.beta[j],v.rho);
            cell[j]={a,.2*c*a,.07*a,-.12*c*a};cmax=std::max(cmax,c);amax=std::max(amax,a);
        }
        const auto native=[&](double t){
            for(int j=0;j<2;++j){
                const auto l=face[2*j],r=face[2*j+1],x=cell[j];
                v.cellAl_hat[j]=l.area+t*l.dArea;v.cellQl_hat[j]=l.flow+t*l.dFlow;
                v.cellAr_hat[j]=r.area+t*r.dArea;v.cellQr_hat[j]=r.flow+t*r.dFlow;
                v.Aold[j]=x.area+t*x.dArea;v.Qold[j]=x.flow+t*x.dFlow;
                v.deltaA[j]=v.deltaQ[j]=0.;
            }
            v.A0Star=v.cellAl_hat[0];v.Q0Star=v.cellQl_hat[0];
            v.AMStar=v.cellAr_hat[1];v.QMStar=v.cellQr_hat[1];
            v.RHS(v.Qold,v.Aold,0.,0,work.euler);
            const auto& f=work.euler;
            return Values{f.fluxA[1],f.fluxQ[1],f.RHSQ[0]+(f.fluxQ[1]-f.fluxQ[0])/v.dx,
                f.RHSQ[1]+(f.fluxQ[2]-f.fluxQ[1])/v.dx};
        };
        const auto f=hllFaceDirection(face[1],face[2],material(1));
        check(f.smooth,"native smooth fixture landed on branch boundary");
        std::array<SourceDirection,2> sources{};
        for(int j=0;j<2;++j)sources[j]=mode==0?
            arterialSourceDirection(cell[j],v.rho,v.Cf,v.dbetadx[j],v.dbetaDivideSqrtA0dx[j]):
            balancedSourceDirection(face[2*j],face[2*j+1],material(j),material(j+1),v.Cf,v.dx);
        const Values x{f.area,f.momentum,sources[0].value,sources[1].value};
        const Values d{f.dArea,f.dMomentum,sources[0].derivative,sources[1].derivative};
        const Values scale{amax*cmax,amax*cmax*cmax,amax*cmax*cmax/v.dx,amax*cmax*cmax/v.dx};
        const auto center=native(0.),p=native(2e-5),n=native(-2e-5),p2=native(1e-5),n2=native(-1e-5);
        for(int j=0;j<4;++j){
            near(x[j],center[j],scale[j],5e-11,stats.valueError,"native RHS component value");
            const double fd=(4*(p2[j]-n2[j])/2e-5-(p[j]-n[j])/4e-5)/3;
            near(d[j],fd,scale[j],5e-7,stats.directionError,"native RHS component direction");
        }
        ++stats.cases;
    }
}
}
int main()try{
    Stats s;for(int mode:{0,1,2})run(mode,s);check(s.cases==54,"native test coverage");
    std::cout<<std::setprecision(12)<<"native RHS cases="<<s.cases<<" max_scaled_value_error="<<s.valueError
             <<" max_scaled_direction_error="<<s.directionError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
