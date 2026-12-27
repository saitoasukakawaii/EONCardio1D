#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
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
void identical(const CellSpatialRhs& a,const CellSpatialRhs& b){
    require(a.rhs==b.rhs&&a.ports.size()==b.ports.size(),"workspace RHS changed");
    require(a.mass.inventoryRate==b.mass.inventoryRate&&a.mass.outwardFlow==b.mass.outwardFlow&&
            a.mass.defect==b.mass.defect&&a.mass.scale==b.mass.scale,"workspace mass ledger changed");
    for(std::size_t k=0;k<a.ports.size();++k){
        const auto& x=a.ports[k];const auto& y=b.ports[k];
        require(x.area==y.area&&x.pressure==y.pressure&&x.outflow==y.outflow&&
                x.waveSpeed==y.waveSpeed&&x.dPressureDOutflow==y.dPressureDOutflow,
                "workspace port response changed");
    }
}
void reusable(bool chain){
    auto n=std::make_unique<CoupledNetwork>(config(chain));
    const auto committed=n->checkpointCommitted();
    auto e=n->makeCellResidualEvaluator(),other=n->makeCellResidualEvaluator();
    const auto& l=e->layout();
    require(l.size()==n->cellResidualLayout().size()&&e->ports().size()==n->ports().size(),
            "workspace topology");
    auto x=n->committedCellState(),y=x;
    for(const auto& b:l.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+.001*std::sin(double(j)+.3);
        y[b.areaOffset+j]*=1.-.0005*std::cos(double(j)+.4);
        x[b.flowOffset+j]=1e-8*(2.+.5*std::cos(double(j)));
        y[b.flowOffset+j]=-1e-8*(1.+.5*std::sin(double(j)));
    }
    const std::size_t outlet=chain?3:2;
    const std::array cx{PortCommand{1,Control::outflow,-1e-7},PortCommand{outlet,Control::outflow,0.}};
    const std::array cy{PortCommand{outlet,Control::pressure,20.},PortCommand{1,Control::pressure,0.}};
    const auto rx=n->evaluateCellRhs(x,cx),ry=n->evaluateCellRhs(y,cy);
    CellSpatialRhs out;
    e->evaluateInto(x,cx,out);identical(out,rx);
    const auto* first=out.rhs.data();
    e->evaluateInto(y,cy,out);identical(out,ry);
    const auto* second=out.rhs.data();
    require(first!=second,"output and inactive workspace buffers alias");
    e->evaluateInto(x,cx,out);identical(out,rx);
    require(out.rhs.data()==first,"workspace did not reuse first output buffer");
    // A late boundary failure occurs after reconstruction, internal node
    // solving and first external port publication. It must not leak output.
    auto badCommands=cx;badCommands[1]={outlet,Control::pressure,-1e9};
    rejects([&]{e->evaluateInto(y,badCommands,out);});
    identical(out,rx);
    // A later vessel/cell can fail after the scratch has been partly updated.
    auto bad=y;bad[l.blocks().back().flowOffset+l.blocks().back().cells-1]=1.;
    rejects([&]{e->evaluateInto(bad,cy,out);});identical(out,rx);
    auto dup=cx;dup[1]=dup[0];
    rejects([&]{e->evaluateInto(y,dup,out);});identical(out,rx);
    // Interleaved contexts and alternating candidates must match the
    // fresh-network reference bitwise even after failed probes.
    for(int k=0;k<8;++k){
        const bool reverse=k%2!=0;
        const auto& state=reverse?y:x;
        const auto& commands=reverse?cy:cx;
        const auto& expected=reverse?ry:rx;
        e->evaluateInto(state,commands,out);identical(out,expected);
        identical(other->evaluate(reverse?x:y,reverse?cx:cy),reverse?rx:ry);
        require(out.rhs.data()==(reverse?first:second),"output buffer was not reused");
    }
    // Input may refer to the previous output storage; the swap occurs
    // only after every candidate entry has been consumed.
    CellSpatialRhs alias;alias.rhs=x;
    e->evaluateInto(alias.rhs,cx,alias);identical(alias,rx);
    require(n->checkpointCommitted()==committed&&!n->hasTrial(),"workspace mutated source network");
    n->trialStep(.01*n->maxDt(),cx);
    rejects([&]{(void)n->makeCellResidualEvaluator();});
    identical(e->evaluate(x,cx),rx);
    require(n->hasTrial(),"independent workspace changed a pending source trial");
    n->rollback();require(n->checkpointCommitted()==committed,"source rollback changed checkpoint");
    // The workspace owns its configuration, vessel storage and node state.
    n.reset();
    identical(e->evaluate(y,cy),ry);
    std::cout<<"reusable cell residual chain="<<chain
             <<" exact replay, failed-probe recovery, buffer reuse, ownership PASS\n";
}
void run(bool chain){
    CoupledNetwork n(config(chain));require(n.supportsCellResidual(),"supported elastic residual refused");
    const auto layout=n.cellResidualLayout();auto x=n.committedCellState();
    require(layout.blocks().size()==(chain?2:1)&&x.size()==(chain?36:16),"cell layout shape");
    Vector direction(x.size());
    for(std::size_t j=0;j<x.size();++j)direction[j]=double(j)-20.;
    const auto fixed=layout.toFixedFields(direction);
    std::size_t next=0;
    for(const auto& block:layout.blocks())
        for(std::size_t j=0;j<block.cells;++j,++next)
            require(fixed[next]==direction[block.areaOffset+j] &&
                    fixed[next+x.size()/2]==direction[block.flowOffset+j],"fixed-field permutation");
    require(layout.fromFixedFields(fixed)==direction,"signed field direction roundtrip");
    require(layout.fromFixedFields(layout.toFixedFields(x))==x,"state layout roundtrip");
    rejects([&]{(void)layout.toFixedFields(Vector{x.front()});});
    direction.back()=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{(void)layout.fromFixedFields(direction);});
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
    auto observer=n.makeCellResidualEvaluator();
    const auto ends=observer->sampleVesselEnds(x,cmd);
    require(ends.size()==layout.blocks().size()&&ends.front().label=="up","vessel end order");
    require(ends.front().inlet.axialFlow==q&&ends.back().outlet.axialFlow==0.&&
            ends.front().inlet.area==a.ports.front().area&&
            ends.front().inlet.staticPressurePa==a.ports.front().pressure&&
            ends.back().outlet.staticPressurePa==a.ports.back().pressure,"end flux and axial sign");
    if(chain){
        const auto left=ends[0].outlet,right=ends[1].inlet;
        const auto head=[](const VesselEndState& s){
            return s.staticPressurePa+530.*std::pow(s.axialFlow/s.area,2);
        };
        require(ends[1].label=="down"&&std::abs(left.axialFlow-right.axialFlow)<1.e-15&&
                std::abs(head(left)-head(right))<1.e-5,"junction end mass and head");
    }
    auto failed=cmd;failed[0]={outlet,Control::pressure,-1.e10};
    rejects([&]{observer->sampleVesselEnds(x,failed);});
    require(observer->sampleVesselEnds(x,cmd).back().outlet.area==ends.back().outlet.area&&
            n.checkpointCommitted()==payload&&!n.hasTrial(),"end probe failure recovery or source mutation");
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
    run(false);run(true);reusable(false);reusable(true);
    auto c=config(true);c["solver"]["couplingConservativeJunctions"]=false;
    CoupledNetwork unsupported(c);require(!unsupported.supportsCellResidual(),"unsupported junction advertised");
    const std::array cmd{PortCommand{1,Control::pressure,0.},PortCommand{3,Control::pressure,0.}};
    rejects([&]{unsupported.evaluateCellRhs(unsupported.committedCellState(),cmd);});
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
