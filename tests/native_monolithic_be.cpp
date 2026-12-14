#include "eoncardio1d/MonolithicBE.hpp"
#include <eoncardio0d/experimental/residual_network.hpp>
#include <yaml-cpp/yaml.h>
#include <iomanip>
#include <array>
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
// Check the extracted sparse B,C,D against full analytic JVP, including
// every cell and 0D variable in the probe, not just endpoint basis vectors.
void schurBlockAudit(bool legacy,bool shared){
    auto cfg=config();cfg["network"][0]["M"]=5;cfg["network"][0]["reconstruction"]=legacy?"legacy":"mc";
    CoupledNetwork n(cfg);const auto m=model();const auto initial=m.initial();
    const auto layout=n.cellResidualLayout();const auto n1=layout.size();const double dt=1e-4;
    MonolithicBE p(n,{initial.time_s,initial.x},dt,residualNetworkAdapter(m,[](double,const Vector&){return true;}),
        {storagePort(m,1,"a"),storagePort(m,2,shared?"a":"b")},Vector(n1,1e-5));
    auto x=p.previous();const auto& b=layout.blocks().front();
    const std::array<double,5> profile{.01,.021,.039,.052,.076};
    for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);
    }
    auto e=n.makeCellResidualEvaluator();
    auto approx=e->vesselBlockTridiagonal(std::span<const double>(x).first(n1),dt);
    const auto checkpoint=n.checkpointCommitted();
    const auto inverse=p.freezeVesselSchur(x);
    for(int k=0;k<4;++k){
        Vector r(x.size());
        for(std::size_t j=0;j<r.size();++j)r[j]=(j<n1?1e-7:.1)*std::cos(.4*j+k);
        const auto y=inverse(r),full=p.jvp(x,y);
        Vector z=y;std::fill(z.begin(),z.begin()+n1,0.);
        const auto bz=p.jvp(x,z);
        Vector r1(r.begin(),r.begin()+n1);for(std::size_t j=0;j<n1;++j)r1[j]-=bz[j];
        const auto ref=approx.apply(r1);
        for(std::size_t j=0;j<n1;++j)
            require(std::abs(y[j]-ref[j])<=2e-10*std::max({1e-7,std::abs(y[j]),std::abs(ref[j])}),"Schur upper block equation");
        for(std::size_t j=n1;j<r.size();++j)
            require(std::abs(full[j]-r[j])<=2e-9*std::max({.1,std::abs(full[j]),std::abs(r[j])}),"Schur lower block equation");
        require(y==inverse(r),"frozen Schur replay changed");
    }
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"Schur setup/application mutated accepted state");
    std::cout<<"native Schur block audit legacy="<<legacy<<" shared_storage="<<shared<<" PASS\n";
}
// Multi-vessel Schur block equation check with nonzero internal-node correction.
void junctionSchurAudit(){
    auto cfg=config();cfg["network"][0]["M"]=5;cfg["network"][0].remove("outletType");
    auto down=YAML::Load("{label: down, sn: 2, tn: 3, L: 0.06, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., Pinit: 3866.349, outletType: external, reconstruction: mc}");
    cfg["network"].push_back(down);
    CoupledNetwork n(cfg);const auto m=model();const auto initial=m.initial();
    const auto l=n.cellResidualLayout();const auto n1=l.size();constexpr double dt=1e-4;
    MonolithicBE p(n,{initial.time_s,initial.x},dt,residualNetworkAdapter(m,[](double,const Vector&){return true;}),
        {storagePort(m,1,"a"),storagePort(m,3,"b")},Vector(n1,1e-5));
    auto x=p.previous();constexpr std::array<double,5> profile{.01,.021,.039,.052,.076};
    for(const auto& b:l.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);
    }
    auto e=n.makeCellResidualEvaluator();const auto cells=std::span<const double>(x).first(n1);
    const std::array cmd{PortCommand{1,Control::pressure,pressureToSI(x[n1+m.dof("P_a")])},
                         PortCommand{3,Control::pressure,pressureToSI(x[n1+m.dof("P_b")])}};
    auto t=e->vesselBlockTridiagonal(cells,dt);
    const auto entries=e->junctionCrossEntries(cells,cmd,dt);
    require(!entries.empty(),"multivessel correction missing");
    const SparseCouplingBlock cross(n1,n1,entries);
    const auto checkpoint=n.checkpointCommitted();
    const auto inverse=p.freezeVesselSchur(x,true);
    for(int k=0;k<4;++k){
        Vector r(x.size());for(std::size_t j=0;j<r.size();++j)r[j]=(j<n1?1e-7:.1)*std::cos(.4*j+k);
        const auto y=inverse(r),full=p.jvp(x,y);
        Vector z=y;std::fill(z.begin(),z.begin()+n1,0.);
        const auto bz=p.jvp(x,z),ey=cross.apply(Vector(y.begin(),y.begin()+n1));
        Vector r1(r.begin(),r.begin()+n1);
        for(std::size_t j=0;j<n1;++j)r1[j]-=bz[j]+ey[j];
        const auto ref=t.apply(r1);
        for(std::size_t j=0;j<n1;++j)
            require(std::abs(y[j]-ref[j])<=2e-9*std::max({1e-7,std::abs(y[j]),std::abs(ref[j])}),"junction Schur upper block equation");
        for(std::size_t j=n1;j<r.size();++j)
            require(std::abs(full[j]-r[j])<=2e-9*std::max({.1,std::abs(full[j]),std::abs(r[j])}),"junction Schur lower block equation");
        require(y==inverse(r),"junction Schur replay changed");
    }
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"junction Schur changed accepted state");
    std::cout<<"native multivessel junction Schur block audit PASS\n";
}
int main()try{
    junctionSchurAudit();
    for(bool legacy:{false,true})for(bool shared:{false,true})schurBlockAudit(legacy,shared);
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
    const auto schur=problem.solve(x,xScale,1e-10,options,MonolithicPreconditioner::vesselSchur);
    for(std::size_t k=0;k<x.size();++k)
        require(std::abs(schur.nonlinear.x[k]-solved.nonlinear.x[k])<=2e-8*xScale[k],"Schur changed converged root");
    const auto junction=problem.solve(x,xScale,1e-10,options,MonolithicPreconditioner::junctionSchur);
    for(std::size_t k=0;k<x.size();++k)
        require(std::abs(junction.nonlinear.x[k]-solved.nonlinear.x[k])<=2e-8*xScale[k],"zero-node junction Schur changed root");
    const auto sparse=problem.solve(x,xScale,1e-10,options,MonolithicPreconditioner::junctionSparseSchur);
    for(std::size_t k=0;k<x.size();++k)
        require(std::abs(sparse.nonlinear.x[k]-solved.nonlinear.x[k])<=2e-8*xScale[k],"zero-node sparse junction Schur changed root");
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
        <<" Newton="<<solved.nonlinear.iterations<<" GMRES="<<solved.linearIterations<<" vessel_GMRES="<<vessel.linearIterations<<" schur_GMRES="<<schur.linearIterations<<" junction_GMRES="<<junction.linearIterations<<" sparse_GMRES="<<sparse.linearIterations<<" rollback/commit PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
