// Direct native spatial reconstruction comparison, predictor dt=0.
#include "VesselPlan.h"
#include "eoncardio1d/ReconstructionTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace eon::cardio1d;
namespace {
using Six=std::array<double,6>;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int cases=0,cells=0;double primal=0.,direction=0.;};
void compare(double x,double y,double scale,double tol,double& worst,const char* why){
    const double e=std::abs(x-y)/std::max({scale,std::abs(x),std::abs(y)});
    if(!std::isfinite(e)||e>tol){std::cerr<<why<<" got="<<x<<" expected="<<y<<" error="<<e<<'\n';throw std::runtime_error(why);}
    worst=std::max(worst,e);
}
void run(int mode,ReconstructionKind kind,int count,Stats& stats){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.05, M: 5, Rp: 0.003, Rd: 0.0025, E: 700000., h0: 0.00025, Pd: 0., Pext: 0.}
)");
    auto node=cfg["network"][0];node["M"]=count;
    node["reconstruction"]=kind==ReconstructionKind::characteristic_csl?"characteristic_csl":
                           kind==ReconstructionKind::mc?"mc":"legacy";
    if(mode==1)node["wellBalancedArtery"]=true;
    if(mode==2){node["vesselType"]="vein";node.remove("E");node["K"]=40.;}
    VesselPlan plan(cfg);auto& v=*plan.view().at(0);Workspace work(v.M);
    check(v.M==count&&v.isVein()==(mode==2)&&v.wellBalancedArtery==(mode==1)&&
          v.mcReconstruction==(kind==ReconstructionKind::mc)&&
          v.cslReconstruction==(kind==ReconstructionKind::characteristic_csl),"native fixture mode");
    const auto wall=v.isVein()?WallKind::vein:WallKind::artery;
    const auto n=static_cast<std::size_t>(v.M);
    std::vector<FaceMaterial> mat(n),faces(n+1);std::vector<FaceDirection> cells(n);
    std::vector<ReconstructedCellDirection> output(n);
    for(std::size_t j=0;j<n;++j)mat[j]={v.A0[j],v.beta[j],v.rho,wall};
    for(std::size_t j=0;j<=n;++j)faces[j]={v.A0Interface[j],v.betaInterface[j],v.rho,wall};
    constexpr std::array<double,5> shape{0.,.3,.81,1.1,1.8};
    for(int profile:{0,1,2})for(int sign:{-1,1}){
        for(std::size_t j=0;j<n;++j){
            const double z=profile==0?shape[j]:profile==1?-shape[j]:shape[n-1-j];
            const double p=(mode==2?15.:500.)*z;
            const double a=mode==0?3e-5*(.95+.035*shape[j]):v.getAfromP(p,mat[j].a0,mat[j].beta,0.,0.);
            const double c=v.getWaveSpeed(a,mat[j].a0,mat[j].beta,v.rho);
            cells[j]={a,sign*(1e-8+1e-8*shape[j]),.002*a*std::cos(j+.3),.001*a*c*std::sin(j+.4)};
        }
        const auto native=[&](double t){
            for(std::size_t j=0;j<n;++j){v.Aold[j]=cells[j].area+t*cells[j].dArea;v.Qold[j]=cells[j].flow+t*cells[j].dFlow;}
            v.reconstructCellBoundaryValue(v.Qold,v.Aold,0.,work.reconstruction);
            std::vector<Six> result(n);
            for(std::size_t j=0;j<n;++j)result[j]={v.cellAl_hat[j],v.cellQl_hat[j],v.cellAr_hat[j],v.cellQr_hat[j],v.deltaA[j],v.deltaQ[j]};
            return result;
        };
        reconstructCellDirections(cells,mat,faces,v.dx,kind,mode!=0,output);
        const auto center=native(0.),plus=native(2e-5),minus=native(-2e-5),plus2=native(1e-5),minus2=native(-1e-5);
        for(std::size_t j=0;j<n;++j){
            const auto& x=output[j];check(x.smooth&&x.directional,"native smooth fixture on branch boundary");
            const Six a{x.left.area,x.left.flow,x.right.area,x.right.flow,x.limitedGradient.value,x.flowGradient.value};
            const Six d{x.left.dArea,x.left.dFlow,x.right.dArea,x.right.dFlow,x.limitedGradient.derivative,x.flowGradient.derivative};
            const Six scale{3e-5,3e-5,3e-5,3e-5,mode?mat[j].beta/v.dx:3e-5/v.dx,3e-5/v.dx};
            for(int k=0;k<6;++k){
                compare(a[k],center[j][k],scale[k],1e-11,stats.primal,"native reconstruction value");
                const double fd=(4.*(plus2[j][k]-minus2[j][k])/2e-5-(plus[j][k]-minus[j][k])/4e-5)/3.;
                compare(d[k],fd,scale[k],5e-7,stats.direction,"native reconstruction direction");
            }
            ++stats.cells;
        }
        ++stats.cases;
    }
}
}
int main()try{
    Stats s;for(int mode:{0,1,2})for(auto kind:{ReconstructionKind::legacy,ReconstructionKind::mc})for(int n:{1,5})run(mode,kind,n,s);
    for(int mode:{0,1,2})for(int n:{1,2,3,4,5})run(mode,ReconstructionKind::characteristic_csl,n,s);
    check(s.cases==162&&s.cells==486,"native case coverage");
    std::cout<<std::setprecision(12)<<"native reconstruction cases="<<s.cases<<" cells="<<s.cells
             <<" max_scaled_value_error="<<s.primal<<" max_scaled_direction_error="<<s.direction<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
