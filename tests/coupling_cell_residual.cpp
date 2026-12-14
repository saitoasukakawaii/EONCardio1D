#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void rejects(F f){bool bad=false;try{f();}catch(const std::exception&){bad=true;}require(bad,"invalid residual input accepted");}
YAML::Node config(bool chain){
    auto c=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}
network:
  - {label: up, sn: 1, tn: 2, L: 0.04, M: 8, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., inlet: external, outletType: external}
)");
    if(chain){
        c["network"][0].remove("outletType");
        c["network"].push_back(YAML::Load("{label: down, sn: 2, tn: 3, L: 0.06, M: 10, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0., outletType: external}"));
    }
    return c;
}
void run(bool chain){
    CoupledNetwork n(config(chain));require(n.supportsCellResidual(),"supported elastic residual refused");
    const auto layout=n.cellResidualLayout();auto x=n.committedCellState();
    require(layout.blocks().size()==(chain?2:1)&&x.size()==(chain?36:16),"cell layout shape");
    const auto payload=n.checkpointCommitted();
    const std::size_t outlet=chain?3:2;
    const std::array rest{PortCommand{1,Control::pressure,0.},PortCommand{outlet,Control::pressure,0.}};
    const auto r=n.evaluateCellRhs(x,rest);
    for(double y:r.rhs)require(std::abs(y)<1e-11,"uniform rest residual");
    constexpr double q=1e-7;
    const std::array cmd{PortCommand{outlet,Control::outflow,0.},PortCommand{1,Control::outflow,-q}};
    const auto driven=n.evaluateCellRhs(x,cmd);
    require(driven.ports.size()==2&&driven.ports[0].outflow==-q&&driven.ports[1].outflow==0.,"port ordering");
    require(std::abs(driven.rhs[0]-q/layout.blocks()[0].dx)<1e-12,"native first-cell mass residual");
    require(std::abs(driven.mass.inventoryRate-q)<1e-15&&std::abs(driven.mass.defect)<1e-15,"native volume rate");
    // Arbitrary nonuniform positive candidate, not a state reached by a trial.
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+.001*std::sin(static_cast<double>(j));
        x[b.flowOffset+j]=q*(.2+.1*std::cos(static_cast<double>(j)));
    }
    const auto a=n.evaluateCellRhs(x,cmd),b=n.evaluateCellRhs(x,cmd);
    require(a.rhs==b.rhs&&a.mass.defect==b.mass.defect,"repeatable native evaluation");
    long double sum=0.;
    for(const auto& blk:layout.blocks())for(std::size_t j=0;j<blk.cells;++j)
        sum+=static_cast<long double>(blk.dx)*a.rhs[blk.areaOffset+j];
    require(std::abs(sum-q)<1e-15,"independent finite-volume mass sum");
    const double h=.01*n.maxDt();
    auto old=x;for(std::size_t j=0;j<x.size();++j)old[j]-=h*a.rhs[j];
    const auto f=backwardEulerCellResidual(layout,x,old,a.rhs,h);
    for(double y:f)require(std::abs(y)<1e-18,"manufactured native BE residual");
    auto bad=x;bad[0]=0.;rejects([&]{n.evaluateCellRhs(bad,cmd);});
    bad=x;bad[layout.blocks()[0].flowOffset]=1.;rejects([&]{n.evaluateCellRhs(bad,cmd);});
    auto dup=cmd;dup[0]=dup[1];rejects([&]{n.evaluateCellRhs(x,dup);});
    auto invalid=cmd;invalid[0].value=std::numeric_limits<double>::quiet_NaN();rejects([&]{n.evaluateCellRhs(x,invalid);});
    require(!n.hasTrial()&&n.checkpointCommitted()==payload,"residual evaluation changed accepted state");
    // With a uniform accepted state the zero-predictor RHS agrees with the
    // first explicit step; verify directly using the production stepper.
    n.trialStep(h,cmd);
    rejects([&]{n.evaluateCellRhs(x,cmd);});require(n.hasTrial(),"residual call destroyed pending trial");
    const auto fields=n.trialFields();
    for(std::size_t k=0;k<layout.blocks().size();++k){
        const auto& blk=layout.blocks()[k];
        for(std::size_t j=0;j<blk.cells;++j){
            const double initialArea=std::numbers::pi*.003*.003;
            require(std::abs(fields[k].area[j]-(initialArea+h*driven.rhs[blk.areaOffset+j]))<1e-15,
                    "explicit area increment versus spatial RHS");
            require(std::abs(fields[k].flow[j]-h*driven.rhs[blk.flowOffset+j])<1e-15,
                    "explicit flow increment versus spatial RHS");
        }
    }
    n.rollback();require(n.checkpointCommitted()==payload,"rollback after residual test");
    std::cout<<"native cell residual chain="<<chain<<" PASS\n";
}
}
int main()try{
    run(false);run(true);
    auto c=config(true);c["solver"]["couplingConservativeJunctions"]=false;
    CoupledNetwork unsupported(c);require(!unsupported.supportsCellResidual(),"unsupported junction advertised");
    const std::array cmd{PortCommand{1,Control::pressure,0.},PortCommand{3,Control::pressure,0.}};
    rejects([&]{unsupported.evaluateCellRhs(unsupported.committedCellState(),cmd);});
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
