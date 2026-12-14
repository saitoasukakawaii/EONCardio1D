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
constexpr std::array<const char*,4> names{"cellJacobi","vesselTridiagonal","vesselSchur","junctionSchur"};
PhysicalInverse freeze(MonolithicBE& p,const Vector& x,std::size_t pc){
    switch(pc){
        case 0:return p.freezeBlockJacobi(x);
        case 1:return p.freezeVesselTridiagonal(x);
        case 2:return p.freezeVesselSchur(x);
        case 3:return p.freezeVesselSchur(x,true);
        default:throw std::logic_error("unknown benchmark preconditioner");
    }
}
void run(std::size_t vessels,double ratio,std::size_t repeats,std::ostream& csv,std::size_t& rows){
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
    for(std::size_t repeat=0;repeat<repeats;++repeat){
        for(std::size_t slot=0;slot<names.size();++slot){
            const auto pc=(slot+repeat)%names.size();
            try{
                const auto receipt=benchmarkFrozenLinear(rhs,reference,xs,rs,[&]{return freeze(p,x,pc);},
                    jvp,[&](const Vector& b,auto apply){return restartedGMRES(b,apply,options);},2e-9,5e-6);
                require(receipt.iterations>0&&receipt.inverseCalls==receipt.jvpCalls+1,
                    "GMRES benchmark accounting");
                csv<<vessels<<','<<cellsPerVessel*vessels<<','<<x.size()<<','<<dt<<','<<cflDt<<','<<ratio<<','
                   <<repeat<<','<<names[pc]<<','<<receipt.iterations<<','<<receipt.inverseCalls<<','<<receipt.jvpCalls<<','
                   <<receipt.setupMs<<','<<receipt.solveMs<<','<<receipt.inverseMs<<','<<receipt.jvpMs<<','
                   <<receipt.relativeResidual<<','<<receipt.relativeSolutionError<<'\n';
                csv.flush();require(bool(csv),"benchmark CSV write failed");++rows;
                std::cout<<"pc benchmark vessels="<<vessels<<" ratio="<<ratio<<" repeat="<<repeat<<" pc="<<names[pc]
                    <<" iterations="<<receipt.iterations<<" jvp_calls="<<receipt.jvpCalls
                    <<" setup_ms="<<receipt.setupMs<<" solve_ms="<<receipt.solveMs
                    <<" relative_residual="<<receipt.relativeResidual
                    <<" relative_solution_error="<<receipt.relativeSolutionError<<" PASS\n";
            }catch(const std::exception& e){
                throw std::runtime_error("benchmark vessels="+std::to_string(vessels)+" ratio="+std::to_string(ratio)+
                    " pc="+names[pc]+": "+e.what());
            }
        }
    }
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"benchmark mutated accepted state");
}
}
int main(int argc,char** argv)try{
    if(argc>3)throw std::invalid_argument("usage: native-monolithic-pc-benchmark [--smoke|--extended] [output.csv]");
    const std::string mode=argc>1?argv[1]:"--smoke";
    if(mode!="--smoke"&&mode!="--extended")throw std::invalid_argument("unknown benchmark mode");
    const std::string output=argc>2?argv[2]:"mono-pc-benchmark.csv";
    std::ofstream csv(output);csv.imbue(std::locale::classic());csv<<std::setprecision(17);
    require(bool(csv),"cannot open benchmark CSV");
    csv<<"vessels,cells,dofs,dt_s,committed_cfl_dt_s,dt_over_committed_cfl,repeat,pc,iterations,inverse_calls,jvp_calls,"
          "setup_ms,solve_ms,inverse_ms,jvp_ms,relative_residual,relative_solution_error\n";
    std::cout<<std::setprecision(12);
    const bool extended=mode=="--extended";
    const std::vector<std::size_t> sizes=extended?std::vector<std::size_t>{2,8,32,64}:std::vector<std::size_t>{2,8};
    const std::vector<double> ratios=extended?std::vector<double>{.5,2.,4.,8.}:std::vector<double>{.5,2.};
    const std::size_t repeats=extended?3:1;
    std::size_t rows=0;
    for(auto n:sizes)for(auto ratio:ratios)run(n,ratio,repeats,csv,rows);
    require(rows==sizes.size()*ratios.size()*repeats*names.size(),"missing benchmark samples");
    std::cout<<"native frozen PC benchmark samples="<<rows<<" mode="<<mode<<" PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
