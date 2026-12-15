#include "eoncardio1d/Cardio0DBridge.hpp"
#include <yaml-cpp/yaml.h>
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio;

void require(bool ok,const char* text) { if(!ok) throw std::runtime_error(text); }

// Exercise the real topology builder, not just the orientation-free kernel.
void multiway(int parents,int daughters) {
    auto cfg=YAML::Load("blood: {rho: 1060, mu: 0.004}\nsolver: {Ccfl: 0.4, junctionRiemann: true}");
    std::vector<PortCommand> commands;
    for (int i=0;i<parents+daughters;++i) {
        const bool incoming=i<parents;
        auto v=YAML::Load("{L: 0.1, M: 8, R0: 0.002, E: 500000, hR: 0.1, Pd: 12000, Pinit: 12000}");
        v["label"]="v"+std::to_string(i);
        v["sn"]=incoming?i+2:1; v["tn"]=incoming?1:i+2;
        v[incoming?"inlet":"outletType"]="external";
        cfg["network"].push_back(v);
        commands.push_back({std::size_t(i+2),Control::outflow,i==0?-1e-6:0.});
    }
    CoupledNetwork network(cfg);
    auto trial=network.trialWindow(.03,commands,.7);
    require(trial.junctions.solves==trial.substeps && trial.junctions.shocks>0 &&
            trial.junctions.maxImbalance<1e-13 && std::abs(trial.volumeResidual)<1e-15,"multiway imbalance");
    require(trial.cuffWindow.nodes.empty() && trial.cuffWindow.segments.empty(),"monitor enabled by default");
    network.rollback();
}

int main(int argc,char** argv) try {
    require(argc==2,"expected cuff network");
    multiway(1,2); multiway(2,1); multiway(1,3); multiway(2,2); multiway(3,1);
    auto cfg=YAML::LoadFile(argv[1]);
    auto net=cfg["network"];
    net[0]["inlet"]="external";
    net[0].remove("inlet file");
    net[2]["outletType"]="external";
    net[1]["edge_fraction"]=0.;
    for(auto v:net) v["M"]=8;
    cfg["Cuff"]=YAML::Load("{start_s: 0, inflate_s: 0.25, hold_s: 0.05, deflate_s: 0.25, peak_mmhg: 150, air_ml: 180}");
    cfg["solver"]["cuffMonitor"]=true;
    CoupledNetwork one(cfg);
    require(!one.supportsCellResidual() && !one.supportsLocalTime(),"unsupported JRS algorithm exposed");

    Config c;
    Node cap; cap.name="C"; cap.ep=.5; cap.vinit=190.;
    c.nodes.push_back(cap);
    for(auto id:{"J1","J2"}) {
        Node j; j.name=id; j.activation=Activation::junction; c.nodes.push_back(j);
        Branch e; e.name=std::string("R")+id; e.from=id; e.to="C"; e.r=1.; c.branches.push_back(e);
    }
    Cardio0DBridge zero(c,one.ports(),{{1,"J1"},{4,"J2"}});
    const double volume=zero.volume()+one.volume();
    Vector q(2,0.), qs(2,1e-6), ps(2,1e4);
    double drift=0.,peak=0.,moved=0.;
    for(int step=0;step<552;++step) {
        auto s=advanceClosedLoop(one,zero,.001,q,qs,ps,.7,1e-8,1e-13);
        q=s.nonlinear.x;
        const auto& a=s.distributed;
        require(a.junctions.solves==2*a.substeps && a.junctions.maxImbalance<1e-13,"inactive JRS or imbalance");
        const auto& monitor=a.cuffWindow;
        require(monitor.nodes.size()==2 && monitor.segments.size()==1,"missing trial monitor");
        for(const auto& node:monitor.nodes)
            require(node.stats.solves==a.substeps && node.lastMidpoint>=a.startTime &&
                    node.lastMidpoint<=a.endTime,"monitor leaked from another trial");
        const auto& segment=monitor.segments.front();
        require(segment.cell==4 && segment.vessel==2 && segment.compressedSeconds>=0 &&
                segment.compressedSeconds<=.001+1e-14,"bad cuff window");
        if(step==274) require(segment.ptmMmHg<0 && segment.compressedSeconds>.00099,"missing compression");
        require(one.time()==zero.time(),"time mismatch");
        peak=std::max(peak,a.cuffPressureMmHg);
        moved=std::max(moved,std::abs(a.cuffDisplacementMl));
        drift=std::max(drift,std::abs(volume-(one.volume()+zero.volume())));
        if(step==274) {
            auto saved=one.checkpointCommitted();
            auto clone=one.cloneCommitted();
            CoupledNetwork restart(cfg);
            restart.restoreCommitted(saved);
            std::vector<PortCommand> flows{{1,Control::outflow,q[0]},{4,Control::outflow,q[1]}};
            bool failed=false;
            try { one.trialWindow(.01,flows,.7,1); } catch(const std::runtime_error&) { failed=true; }
            require(failed && !one.hasTrial() && one.checkpointCommitted()==saved,"failed trial mutated network");
            auto test=one.trialWindow(.001,flows,.7); one.rollback();
            for(auto* v:{clone.get(),&restart,&one}) {
                auto repeat=v->trialWindow(.001,flows,.7);
                require(repeat.cuffPressureMmHg==test.cuffPressureMmHg && repeat.volumeAfter==test.volumeAfter &&
                        repeat.ports[0].meanPressure==test.ports[0].meanPressure &&
                        repeat.cuffWindow.nodes.at(0).peakPa==test.cuffWindow.nodes.at(0).peakPa &&
                        repeat.cuffWindow.segments.at(0).peakRadialVelocity==
                            test.cuffWindow.segments.at(0).peakRadialVelocity,"inflated restart divergence");
                v->rollback();
            }
        }
        if(step==551) require(a.cuffPressureMmHg==0.,"incomplete release");
    }
    require(drift<1e-13 && peak>140. && peak<150. && moved>.01,"volume or bladder response");
    std::cout<<"JRS closed loop peak mmHg "<<peak<<" displacement mL "<<moved<<" volume drift m3 "<<drift<<'\n';
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
