#include "eoncardio1d/MonolithicBE.hpp"
#include "eoncardio1d/FrozenLinearBenchmark.hpp"
#include <eoncardio0d/experimental/residual_network.hpp>
#include <yaml-cpp/yaml.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <string>

using namespace eon::cardio1d;
namespace zd=eon::cardio::experimental;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
constexpr std::size_t cellsPerVessel=5;
YAML::Node config(std::size_t count){
    auto c=YAML::Load("blood: {rho: 1060., mu: 0.004, sigma: 0.5}\nsolver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}\nnetwork: []");
    for(std::size_t j=0;j<count;++j){
        auto v=YAML::Load("{L: 0.04, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., Pinit: 3866.349, reconstruction: mc}");
        v["label"]="v"+std::to_string(j);v["sn"]=j+1;v["tn"]=j+2;
        if(j==0)v["inlet"]="external";
        if(j+1==count)v["outletType"]="external";
        c["network"].push_back(v);
    }
    return c;
}
zd::ResidualNetwork model(){
    zd::ResidualNode a,b;a.name="a";b.name="b";a.initial_volume=30.;b.initial_volume=28.;
    zd::ResidualBranch r;r.name="r";r.from="b";r.to="a";r.r=3.;
    return {{a,b},{r}};
}
void run(std::size_t vessels,double ratio,double& worstDense,double& worstResidual,std::size_t& maxRows){
    CoupledNetwork n(config(vessels));const auto m=model();const auto initial=m.initial();
    const auto layout=n.cellResidualLayout();const auto n1=layout.size();
    require(n1==2*cellsPerVessel*vessels,"unexpected benchmark layout");
    const auto checkpoint=n.checkpointCommitted();
    const double cflDt=n.maxDt(),dt=ratio*cflDt;
    require(std::isfinite(dt)&&dt>0.,"invalid benchmark time step");
    Vector scale1(n1,1e-5);
    const auto committed=n.committedCellState();
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j)
        scale1[b.areaOffset+j]=std::max(1e-5,committed[b.areaOffset+j]);
    MonolithicBE p(n,{initial.time_s,initial.x},dt,residualNetworkAdapter(m,[](double,const Vector&){return true;}),
        {storagePort(m,1,"a"),storagePort(m,vessels+1,"b")},scale1);
    auto x=p.previous();Vector xs=p.residualScale(),rs=p.residualScale();
    constexpr std::array<double,cellsPerVessel> profile{.01,.021,.039,.052,.076};
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);
    }
    // Fixed benchmark scales: SI cell variables, 0D storage/time scales.
    // The differential rows are rates, unlike the 1D BE increment rows.
    // Normalize by characteristic state/dt for this comparison only;
    // this is not a change to the production nonlinear solver's scaling.
    const auto sys=m.system();
    for(std::size_t j=0;j<initial.x.size();++j){
        xs[n1+j]=std::max(1.,std::abs(initial.x[j]));
        if(sys.differential[j])rs[n1+j]=xs[n1+j]/dt;
    }
    Vector reference(x.size());
    for(std::size_t j=0;j<x.size();++j)reference[j]=xs[j]*(.2+.08*std::sin(.37*j+.2));
    const auto jvp=[&](const Vector& d){return p.jvp(x,d);};
    // Exactly the same frozen operator, manufactured solution and RHS for
    // every PC. Build the native base outside the timed section.
    const auto rhs=jvp(reference);
    KrylovOptions options;options.restart=40;options.maxLinearIterations=480;options.relativeLinearTolerance=1e-9;
    SparseEndpointStats stats;
    const auto receipt=benchmarkFrozenLinear(rhs,reference,xs,rs,[&]{return p.freezeSparseJunctionSchur(x,&stats);},
        jvp,[&](const Vector& b,auto apply){return restartedGMRES(b,apply,options);},2e-9,5e-6);
    require(receipt.iterations>0&&receipt.inverseCalls==receipt.jvpCalls+1,"sparse GMRES accounting");
    require(stats.rows==4*(vessels-1)&&stats.localSolves==stats.rows,"unexpected native endpoint rows or setup count");
    require(stats.reducedEntries>0&&stats.factorEntries<=40*stats.rows,"native chain sparse fill");
    if(vessels>=66)require(stats.rows>256,"native fixture did not exceed dense limit");
    if(vessels<=8){
        const auto dense=p.freezeVesselSchur(x,true),sparse=p.freezeSparseJunctionSchur(x);
        const auto a=dense(rhs),b=sparse(rhs);double error=0.,norm=0.;
        for(std::size_t k=0;k<a.size();++k){error=std::hypot(error,(a[k]-b[k])/xs[k]);norm=std::hypot(norm,a[k]/xs[k]);}
        require(std::isfinite(error)&&std::isfinite(norm)&&norm>0.&&error/norm<=2e-10,"dense/sparse coupled inverse mismatch");
        worstDense=std::max(worstDense,error/norm);
    }
    worstResidual=std::max(worstResidual,receipt.relativeResidual);maxRows=std::max(maxRows,stats.rows);
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"sparse qualification mutated accepted state");
    std::cout<<"native sparse vessels="<<vessels<<" ratio="<<ratio<<" endpoint_rows="<<stats.rows
        <<" reduced_entries="<<stats.reducedEntries<<" factor_entries="<<stats.factorEntries
        <<" local_solves="<<stats.localSolves<<" iterations="<<receipt.iterations
        <<" relative_residual="<<receipt.relativeResidual<<" relative_solution_error="<<receipt.relativeSolutionError<<" PASS\n";
}
}
int main()try{
    std::cout<<std::setprecision(12);double worstDense=0.,worstResidual=0.;std::size_t maxRows=0,cases=0;
    for(std::size_t n:{2u,8u,66u,130u})for(double ratio:{.5,2.}){run(n,ratio,worstDense,worstResidual,maxRows);++cases;}
    require(cases==8&&maxRows>256,"native sparse qualification coverage");
    std::cout<<"native sparse junction cases="<<cases<<" max_rows="<<maxRows<<" max_dense_difference="<<worstDense
        <<" max_relative_residual="<<worstResidual<<" PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
