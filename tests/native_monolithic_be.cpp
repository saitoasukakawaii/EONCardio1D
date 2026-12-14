#include "eoncardio1d/MonolithicBE.hpp"
#include <eoncardio0d/experimental/residual_network.hpp>
#include <yaml-cpp/yaml.h>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace zd=eon::cardio::experimental;
void require(bool x,const char* why){if(!x)throw std::runtime_error(why);}
YAML::Node config(){return YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.04, M: 1, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., Pinit: 3866.349, inlet: external, outletType: external, reconstruction: mc}
)");}
zd::ResidualNetwork model(){
    zd::ResidualNode a,b;a.name="a";b.name="b";a.initial_volume=30.;b.initial_volume=28.;
    zd::ResidualBranch r;r.name="r";r.from="b";r.to="a";r.r=3.;
    return {{a,b},{r}};
}
int main()try{
    CoupledNetwork n(config());const auto m=model();const auto initial=m.initial();
    MonolithicState z{initial.time_s,initial.x};
    const auto before=n.checkpointCommitted();const auto zbefore=z.x;
    const auto l=n.cellResidualLayout();Vector cellScale(l.size(),1e-5);
    const double dt=1e-4;
    MonolithicBE problem(n,z,dt,residualNetworkAdapter(m,[](double,const Vector&){return true;}),
        {storagePort(m,1,"a"),storagePort(m,2,"b")},cellScale);
    auto x=problem.previous();Vector dx(x.size(),.01);
    dx[0]=1e-7;dx[1]=1e-8;
    const auto j=problem.jvp(x,dx);
    constexpr double h=1e-3;
    auto plus=x,minus=x;for(std::size_t k=0;k<x.size();++k){plus[k]+=h*dx[k];minus[k]-=h*dx[k];}
    const auto fp=problem.residual(plus),fm=problem.residual(minus);
    double worst=0.;
    for(std::size_t k=0;k<x.size();++k){
        const double fd=(fp[k]-fm[k])/(2*h);
        worst=std::max(worst,std::abs(fd-j[k])/std::max({problem.residualScale()[k],std::abs(fd),std::abs(j[k])}));
    }
    require(worst<3e-6,"coupled JVP difference");
    Vector xScale(x.size(),10.);xScale[0]=1e-5;xScale[1]=1e-5;
    KrylovOptions options;options.relativeLinearTolerance=1e-8;
    const auto solved=problem.solve(x,xScale,1e-10,options);
    const auto vessel=problem.solve(x,xScale,1e-10,options,MonolithicPreconditioner::vesselTridiagonal);
    for(std::size_t k=0;k<x.size();++k)
        require(std::abs(vessel.nonlinear.x[k]-solved.nonlinear.x[k])<=2e-8*xScale[k],"preconditioner changed converged root");
    require(n.checkpointCommitted()==before&&z.x==zbefore,"solve mutated committed domain");
    const auto audit=problem.audit(solved.nonlinear.x);require(std::abs(audit.defectMl)<1e-7,"closed coupled volume");
    bool rejected=false;try{auto bad=solved.nonlinear.x;bad[0]*=1.01;problem.accept(n,z,bad);}
    catch(const std::runtime_error&){rejected=true;}
    require(rejected&&n.checkpointCommitted()==before&&z.x==zbefore&&!n.hasTrial(),"failed coupled accept changed state");
    const auto r=problem.accept(n,z,solved.nonlinear.x);
    require(n.time()==dt&&z.time==dt&&!n.hasTrial()&&std::abs(r.volumeResidual)<1e-15,"coupled commit");
    auto replay=n.cloneCommitted();require(replay->checkpointCommitted()==n.checkpointCommitted(),"BE checkpoint replay");
    rejected=false;try{problem.accept(n,z,solved.nonlinear.x);}catch(const std::logic_error&){rejected=true;}
    require(rejected,"stale coupled candidate accepted");
    std::cout<<std::setprecision(12)<<"native mono BE JVP_error="<<worst<<" volume_defect_ml="<<audit.defectMl
        <<" Newton="<<solved.nonlinear.iterations<<" GMRES="<<solved.linearIterations<<" vessel_GMRES="<<vessel.linearIterations<<" rollback/commit PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
