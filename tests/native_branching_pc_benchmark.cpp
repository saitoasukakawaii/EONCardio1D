#include "eoncardio1d/MonolithicBE.hpp"
#include "eoncardio1d/FrozenLinearBenchmark.hpp"
#include <eoncardio0d/experimental/residual_network.hpp>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace eon::cardio1d;
namespace zd=eon::cardio::experimental;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
constexpr std::size_t cellsPerVessel=5;
struct Tree {
    std::size_t branching,depth,vessels=0,leaves=1,junctions=0;
    Tree(std::size_t branches,std::size_t levels):branching(branches),depth(levels){
        require((branching==2||branching==3)&&depth>0&&depth<=6,"invalid branching benchmark tree");
        for(std::size_t level=0;level<=depth;++level){
            vessels+=leaves;
            if(level<depth)leaves*=branching;
        }
        junctions=vessels-leaves;
        require(branching*junctions==vessels-1,"incomplete benchmark tree");
    }
    const char* name()const{return branching==2?"binary_tree":"ternary_tree";}
    std::size_t endpointRows()const{return 2*(branching+1)*junctions;}
};
YAML::Node config(const Tree& tree){
    auto c=YAML::Load("blood: {rho: 1060., mu: 0.004, sigma: 0.5}\nsolver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}\nnetwork: []");
    // Breadth-first vessel numbering: vessel j terminates at node j+2.
    // Its children start at that same node. Only the root starts at 1;
    // all vessels in the final level terminate at external leaf ports.
    for(std::size_t j=0;j<tree.vessels;++j){
        auto v=YAML::Load("{L: 0.04, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., Pinit: 3866.349, reconstruction: mc}");
        v["label"]="v"+std::to_string(j);
        v["sn"]=j==0?1:(j-1)/tree.branching+2;
        v["tn"]=j+2;
        if(j==0)v["inlet"]="external";
        if(j>=tree.junctions)v["outletType"]="external";
        c["network"].push_back(v);
    }
    return c;
}
zd::ResidualNetwork model(){
    zd::ResidualNode a,b;a.name="a";b.name="b";a.initial_volume=30.;b.initial_volume=28.;
    zd::ResidualBranch r;r.name="r";r.from="b";r.to="a";r.r=3.;
    return {{a,b},{r}};
}
constexpr std::array<const char*,5> names{
    "cellJacobi","vesselTridiagonal","vesselSchur","junctionSchur","junctionSparseSchur"};
PhysicalInverse freeze(MonolithicBE& p,const Vector& x,std::size_t pc,SparseEndpointStats& stats){
    switch(pc){
        case 0:return p.freezeBlockJacobi(x);
        case 1:return p.freezeVesselTridiagonal(x);
        case 2:return p.freezeVesselSchur(x);
        case 3:return p.freezeVesselSchur(x,true);
        case 4:return p.freezeSparseJunctionSchur(x,&stats);
        default:throw std::logic_error("unknown branching benchmark preconditioner");
    }
}
double compareDenseSparse(MonolithicBE& p,const Vector& x,const Vector& rhs,const Vector& scales){
    const auto dense=p.freezeVesselSchur(x,true),sparse=p.freezeSparseJunctionSchur(x);
    const auto a=dense(rhs),b=sparse(rhs);
    require(a.size()==x.size()&&b.size()==x.size(),"dense/sparse branching inverse shape");
    double error=0.,norm=0.;
    for(std::size_t k=0;k<a.size();++k){
        error=std::hypot(error,(a[k]-b[k])/scales[k]);
        norm=std::hypot(norm,a[k]/scales[k]);
    }
    require(std::isfinite(error)&&std::isfinite(norm)&&norm>0.&&error/norm<=2e-10,
        "dense/sparse branching inverse mismatch");
    return error/norm;
}
double inventoryJvpError(const CellResidualLayout& layout,const zd::ResidualNetwork& m,
    const Vector& rhs,const Vector& reference,double dt){
    // Independently sum the full coupled directional equations. All leaf
    // exchanges must cancel once between 1D volume and the shared storage b;
    // the external ledger is the only subtraction from total inventory.
    long double lhs=0.,expected=0.,scale=0.;
    const auto add=[&](long double actual,long double wanted){
        lhs+=actual;expected+=wanted;scale+=std::abs(actual)+std::abs(wanted);
    };
    for(const auto& block:layout.blocks())for(std::size_t j=0;j<block.cells;++j){
        const auto k=block.areaOffset+j;const long double weight=1e6L*block.dx/dt;
        add(weight*rhs[k],weight*reference[k]);
    }
    const auto storage=[&](const char* name,long double sign){
        const auto k=layout.size()+m.dof(name);
        add(sign*rhs[k],sign*reference[k]/dt);
    };
    storage("V_a",1.);storage("V_b",1.);storage("external_net_ml",-1.);
    require(std::isfinite(lhs)&&std::isfinite(expected)&&std::isfinite(scale)&&scale>0.,
        "invalid branching inventory JVP audit");
    const long double error=std::abs(lhs-expected)/scale;
    require(std::isfinite(error)&&error<=5e-12L,"branching inventory JVP conservation failed");
    return static_cast<double>(error);
}
struct Summary {
    std::size_t rows=0,cases=0,maxEndpointRows=0;
    double worstResidual=0.,worstSolution=0.,worstDense=0.,worstInventory=0.;
};
void run(const Tree& tree,double ratio,std::size_t repeats,std::ostream& csv,Summary& summary){
    CoupledNetwork n(config(tree));const auto m=model();const auto initial=m.initial();
    const auto layout=n.cellResidualLayout();const auto n1=layout.size();
    require(layout.blocks().size()==tree.vessels&&n1==2*cellsPerVessel*tree.vessels,
        "unexpected branching benchmark layout");
    for(const auto& block:layout.blocks())require(block.cells==cellsPerVessel,"unexpected branching vessel cells");
    require(n.ports().size()==tree.leaves+1,"missing branching external ports");
    std::set<std::size_t> expectedPorts{1};
    for(std::size_t j=tree.junctions;j<tree.vessels;++j)expectedPorts.insert(j+2);
    std::vector<StoragePortBinding> bindings;bindings.reserve(n.ports().size());
    for(const auto& port:n.ports()){
        require(expectedPorts.erase(port.node)==1,"duplicate or incorrect branching port node");
        require(port.end==(port.node==1?End::inlet:End::outlet),"incorrect branching port orientation");
        bindings.push_back(storagePort(m,port.node,port.node==1?"a":"b"));
    }
    require(expectedPorts.empty(),"incomplete branching root/leaf port map");
    // Every leaf shares storage b. Reverse the native port order to
    // exercise binding canonicalization and accumulated storage coupling.
    std::reverse(bindings.begin(),bindings.end());
    const auto checkpoint=n.checkpointCommitted();
    const double cflDt=n.maxDt(),dt=ratio*cflDt;
    require(std::isfinite(cflDt)&&cflDt>0.&&std::isfinite(dt)&&dt>0.,"invalid branching benchmark time step");
    Vector scale1(n1,1e-5);const auto committed=n.committedCellState();
    for(const auto& block:layout.blocks())for(std::size_t j=0;j<block.cells;++j)
        scale1[block.areaOffset+j]=std::max(1e-5,committed[block.areaOffset+j]);
    MonolithicBE p(n,{initial.time_s,initial.x},dt,
        residualNetworkAdapter(m,[](double,const Vector&){return true;}),std::move(bindings),scale1);
    auto x=p.previous();Vector xs=p.residualScale(),rs=p.residualScale();
    constexpr std::array<double,cellsPerVessel> profile{.01,.021,.039,.052,.076};
    for(const auto& block:layout.blocks())for(std::size_t j=0;j<block.cells;++j){
        x[block.areaOffset+j]*=1.+profile[j];
        x[block.flowOffset+j]=1e-8*(1.+12.*profile[j]);
    }
    // Benchmark-only scales: 1D SI increments and 0D storage/time rates.
    // The production residual and nonlinear acceptance scales are untouched.
    const auto sys=m.system();
    for(std::size_t j=0;j<initial.x.size();++j){
        xs[n1+j]=std::max(1.,std::abs(initial.x[j]));
        if(sys.differential[j])rs[n1+j]=xs[n1+j]/dt;
    }
    Vector reference(x.size());
    for(std::size_t j=0;j<x.size();++j)reference[j]=xs[j]*(.2+.08*std::sin(.37*j+.2));
    const auto jvp=[&](const Vector& d){return p.jvp(x,d);};
    // Build the native directional base before timing. Every PC receives
    // the same frozen operator, known solution, RHS, scales and GMRES limits.
    const auto rhs=jvp(reference);
    const double inventoryError=inventoryJvpError(layout,m,rhs,reference,dt);
    summary.worstInventory=std::max(summary.worstInventory,inventoryError);
    const bool boundedDense=tree.endpointRows()<=256;
    std::optional<double> denseError;
    if(boundedDense){
        denseError=compareDenseSparse(p,x,rhs,xs); // outside all measured sections
        summary.worstDense=std::max(summary.worstDense,*denseError);
    }
    const std::vector<std::size_t> choices=boundedDense?std::vector<std::size_t>{0,1,2,3,4}:
        std::vector<std::size_t>{0,1,2,4};
    KrylovOptions options;options.restart=40;options.maxLinearIterations=480;options.relativeLinearTolerance=1e-9;
    for(std::size_t repeat=0;repeat<repeats;++repeat)for(std::size_t slot=0;slot<choices.size();++slot){
        const auto pc=choices[(slot+repeat)%choices.size()];
        try{
            SparseEndpointStats stats{};
            const auto receipt=benchmarkFrozenLinear(rhs,reference,xs,rs,[&]{return freeze(p,x,pc,stats);},
                jvp,[&](const Vector& b,auto apply){return restartedGMRES(b,apply,options);},2e-9,5e-6);
            require(receipt.iterations>0&&receipt.inverseCalls==receipt.jvpCalls+1,
                "branching GMRES benchmark accounting");
            if(pc==4){
                require(stats.rows==tree.endpointRows()&&stats.localSolves==stats.rows,
                    "unexpected branching endpoint rows or local solve count");
                // Enforce the solver's explicit absolute entry budget. Fill
                // is recorded, without assuming a topology-independent slope.
                require(stats.reducedEntries>=stats.rows&&stats.factorEntries>=stats.rows&&
                    stats.reducedEntries<=SparseEndpointLU::defaultMaxEntries&&
                    stats.factorEntries<=SparseEndpointLU::defaultMaxEntries,
                    "branching sparse entry budget");
                summary.maxEndpointRows=std::max(summary.maxEndpointRows,stats.rows);
            }else require(stats.rows==0&&stats.reducedEntries==0&&stats.factorEntries==0&&stats.localSolves==0,
                "unexpected sparse statistics for another preconditioner");
            const bool unchanged=n.checkpointCommitted()==checkpoint&&!n.hasTrial();
            require(unchanged,"branching benchmark mutated accepted state");
            csv<<tree.name()<<','<<tree.depth<<','<<tree.vessels<<','<<tree.leaves<<','<<n.ports().size()<<','
                <<tree.junctions<<','<<cellsPerVessel*tree.vessels<<','<<x.size()<<','<<dt<<','<<cflDt<<','<<ratio<<','
                <<repeat<<','<<names[pc]<<','<<stats.rows<<','<<stats.reducedEntries<<','<<stats.factorEntries<<','
                <<stats.localSolves<<','<<receipt.iterations<<','<<receipt.inverseCalls<<','<<receipt.jvpCalls<<','
                <<receipt.setupMs<<','<<receipt.solveMs<<','<<receipt.inverseMs<<','<<receipt.jvpMs<<','
                <<receipt.relativeResidual<<','<<receipt.relativeSolutionError<<',';
            if(denseError)csv<<*denseError;
            csv<<','<<inventoryError<<','<<int(unchanged)<<'\n';
            csv.flush();require(bool(csv),"branching benchmark CSV write failed");
            ++summary.rows;
            summary.worstResidual=std::max(summary.worstResidual,receipt.relativeResidual);
            summary.worstSolution=std::max(summary.worstSolution,receipt.relativeSolutionError);
            std::cout<<"branching pc topology="<<tree.name()<<" depth="<<tree.depth<<" vessels="<<tree.vessels
                <<" ratio="<<ratio<<" repeat="<<repeat<<" pc="<<names[pc]<<" iterations="<<receipt.iterations
                <<" endpoint_rows="<<stats.rows<<" factor_entries="<<stats.factorEntries
                <<" relative_residual="<<receipt.relativeResidual<<" relative_solution_error="<<receipt.relativeSolutionError
                <<" PASS\n";
        }catch(const std::exception& e){
            throw std::runtime_error("repeat="+std::to_string(repeat)+" pc="+names[pc]+": "+e.what());
        }
    }
    ++summary.cases;
}
}
int main(int argc,char** argv)try{
    if(argc>3)throw std::invalid_argument("usage: native-branching-pc-benchmark [--smoke|--extended] [output.csv]");
    const std::string mode=argc>1?argv[1]:"--smoke";
    if(mode!="--smoke"&&mode!="--extended")throw std::invalid_argument("unknown branching benchmark mode");
    const std::string output=argc>2?argv[2]:"mono-branching-pc-benchmark.csv";
    std::ofstream csv(output);csv.imbue(std::locale::classic());csv<<std::setprecision(17);
    require(bool(csv),"cannot open branching benchmark CSV");
    csv<<"topology,depth,vessels,leaves,ports,junctions,cells,dofs,dt_s,committed_cfl_dt_s,dt_over_committed_cfl,repeat,pc,"
        "endpoint_rows,reduced_entries,factor_entries,local_solves,iterations,inverse_calls,jvp_calls,setup_ms,solve_ms,"
        "inverse_ms,jvp_ms,relative_residual,relative_solution_error,dense_comparison_error,inventory_jvp_error,checkpoint_unchanged\n";
    csv.flush();require(bool(csv),"branching benchmark CSV header write failed");
    std::cout<<std::setprecision(12);
    const std::size_t repeats=mode=="--extended"?3:1;
    const std::array<Tree,6> trees{{{2,1},{2,3},{2,6},{3,1},{3,2},{3,4}}};
    Summary summary;
    for(const auto& tree:trees)for(double ratio:{.5,2.}){
        try{run(tree,ratio,repeats,csv,summary);}
        catch(const std::exception& e){
            throw std::runtime_error(std::string("branching benchmark topology=")+tree.name()+" depth="+
                std::to_string(tree.depth)+" ratio="+std::to_string(ratio)+": "+e.what());
        }
    }
    require(summary.cases==12&&summary.rows==56*repeats&&summary.maxEndpointRows>256,
        "incomplete branching benchmark coverage");
    std::cout<<"native branching PC benchmark cases="<<summary.cases<<" samples="<<summary.rows<<" mode="<<mode
        <<" max_endpoint_rows="<<summary.maxEndpointRows<<" max_relative_residual="<<summary.worstResidual
        <<" max_relative_solution_error="<<summary.worstSolution<<" max_dense_difference="<<summary.worstDense
        <<" max_inventory_jvp_error="<<summary.worstInventory<<" PASS\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
