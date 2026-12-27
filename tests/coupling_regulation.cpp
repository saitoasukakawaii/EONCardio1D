#include "eoncardio1d/Microcirculation.hpp"
#include <iostream>

using namespace eon::cardio1d;
using namespace eon::cardio1d::micro;
using regulation::Controller;
using regulation::Parameters;

namespace {
void require(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}
void close(double value,double expected,double tol=1.e-12) {
    if(!(std::abs(value-expected)<=tol*std::max(std::abs(expected),1.e-24))) {
        std::cerr<<"got "<<value<<" expected "<<expected<<'\n';
        throw std::runtime_error("regulation reference mismatch");
    }
}
template<class F> void rejected(F f) {
    try {f();} catch(const std::invalid_argument&) {return;}
    throw std::runtime_error("invalid regulation settings accepted");
}

void schedule() {
    Parameters p;
    p.enabled=true; p.referenceFlow=1.e-6; p.pulsatility=false;
    p.tau=24.; p.radiusTolerance=0.;
    require(p.interval(.8)==3 && p.interval(.4)==6 && p.interval(10.)==1,"auto cadence");
    Controller a(p,.8),b(p,.4);
    for(int i=0;i<6;++i) {
        if(i<3) require(a.observe(i*.8,(i+1)*.8,2.e-6,800.),"missed slow beat");
        require(b.observe(i*.4,(i+1)*.4,2.e-6,800.),"missed fast beat");
        if(i<2) require(a.beat().applied==1.,"premature update");
        if(i<5) require(b.beat().applied==1.,"fast HR changed physical time");
    }
    const double expected=1.+p.gain/3.*(-std::expm1(-2.4/p.tau));
    close(a.beat().applied,expected);
    close(b.beat().applied,expected);
    require(a.beat().updates==1 && b.beat().updates==1,"update count");
    p.tau=.001; p.updateCycles=2;
    Controller split(p,1.);
    require(!split.observe(0.,.75,-2.e-6,100.),"partial beat");
    require(split.observe(.75,1.5,4.e-6,120.),"straddled boundary");
    close(split.beat().meanAbsFlow,2.5e-6);
    require(split.observe(1.5,2.,0.,90.),"incomplete second beat");
    close(split.beat().meanAbsFlow,2.e-6);
    close(split.beat().applied,1.+p.gain/3.);
    p.radiusTolerance=.2;
    Controller hold(p,1.);
    for(int i=0;i<10;++i) hold.observe(i,i+1.,0.,1.);
    require(hold.beat().updates==0 && hold.beat().radius<1.,"radius tolerance");
    p.radiusTolerance=0.; p.updateCycles=1;
    Controller low(p,1.);
    low.observe(0.,1.,0.,0.);
    close(low.beat().applied,.8);
    require(low.beat().resistanceRatio()>1.,"low flow should constrict");
    p.pulsatility=true;
    Controller pulse(p,1.),constant(p,1.);
    pulse.observe(0.,.05,p.referenceFlow,500.);
    pulse.observe(.05,.1,p.referenceFlow,1000.);
    pulse.observe(.1,1.,p.referenceFlow,500.);
    constant.observe(0.,1.,p.referenceFlow,525.);
    require(pulse.beat().applied>constant.beat().applied && constant.beat().applied==1.,"pulse sensitivity");
    close(pulse.beat().rpsi,10000./525.);
    p.referenceFlow=0.;
    Controller learned(p,1.);
    learned.observe(0.,1.,0.,0.);
    learned.observe(1.,2.,-2.e-6,1.);
    close(learned.parameters().referenceFlow,2.e-6);
    close(learned.beat().applied,1.);
    for(auto text:{"{enabled: true, tau: 0}","{enabled: true, tau: .nan}",
                   "{enabled: true, updateCycles: -1}","{enabled: true, referenceFlow: -1}",
                   "{enabled: true, gain: 1.5}","{enabled: true, pulsatility: maybe}",
                   "{enabled: true, updateCyles: 3}","{enabled: true, radiusTolerance: -1}","{enable: true}"})
        rejected([&]{regulation::settings(YAML::Load(text)).interval(1.);});
}

YAML::Node caseFor(const std::string& file) {
    auto cfg=YAML::LoadFile(file);
    cfg["solver"]["Period"]=.004;
    cfg["microcirculation"]["steps"]=48;
    cfg["regulation"]=YAML::Load("{enabled: true, tau: 0.04, updateCycles: 2, gain: 0.2, referenceFlow: 1.e-7}");
    return cfg;
}

void storageCases(const std::string& path) {
    for(const auto& spec:{"{type: R, R: 1.4e9}","{type: RC, Rd: 1.4e9, C: 2.e-10}",
                          "{type: RCR, Rp: 1.e8, Rd: 1.3e9, C: 2.e-10}",
                          "{type: RCRL, Rp: 1.e8, Rd: 1.3e9, C: 2.e-10, I: 2.e6}","{}"}) {
        auto cfg=caseFor(path+"/multiWK.yaml");
        auto b=YAML::Load(spec);
        if(b["type"]) {
            b["Pa0"]=10000.;b["Pout"]=8600.;b["artery"]=2;
            cfg["microcirculation"]["beds"][0]=b;
        }
        Network model(cfg);
        const auto initial=model.storage().front();
        std::vector<PortCommand> in{{1,Control::outflow,-1.2e-6}};
        for(int i=1;i<=45;++i) {
            auto before=model.storage().front();
            auto trial=model.trial(in);
            model.rollback();
            require(model.regulationStates().front().controller.beat().cycle==std::size_t((i-1)/10),
                    "rollback counted a beat");
            close(model.storage().front().resistance(),before.resistance());
            auto r=model.trial(in);
            require(trial.ports.at(1).fluxState.outflow==r.ports.at(1).fluxState.outflow,"rollback flow");
            model.commit();
            const auto& c=model.regulationStates().front();
            const auto& beat=c.controller.beat();
            require(beat.updates==std::size_t(i/20) && c.beatComplete==(i%10==0),"incorrect cadence");
            const auto& load=model.storage().front();
            const double factor=beat.resistanceRatio(),q=r.ports.at(1).fluxState.outflow;
            if(load.sections.empty()) close(load.Rp,initial.Rp*factor);
            else close(load.Rp,initial.Rp);
            for(std::size_t j=0;j<load.sections.size();++j) {
                const auto& s=load.sections[j];
                auto ref=before.sections[j];
                ref.advance(model.dt(),q); // the just-finished step used the OLD R
                close(s.p,ref.p); close(s.q,ref.q);
                close(s.R,initial.sections[j].R*factor);
                close(s.I,initial.sections[j].I);close(s.C,initial.sections[j].C);
            }
        }
        require(model.storage().front().resistance()<initial.resistance(),"high flow should dilate");
    }
}

void treeAndPaired(const std::string& path,bool paired,bool wk) {
    auto cfg=caseFor(path);
    if(!wk) cfg["microcirculation"]["beds"][0]["cutoff"]=.001;
    Network n(cfg);
    std::vector<PortCommand> cmd{{1,Control::outflow,-3.7e-7}};
    if(paired) cmd.push_back({4,Control::outflow,3.7e-7});
    const auto& bed=n.treeBeds()[0];
    const auto initial=bed.resistance();
    const double pc0=wk?bed.surrogate()->pc:0.;
    const double volume0=n.network().volume();
    std::vector<Pair> history;
    const auto b=cfg["microcirculation"]["beds"][0];
    const Pair base{b["Pa0"].as<double>(),b[paired?"Pv0":"Pout"].as<double>()};
    for(int i=1;i<=45;++i) {
        const auto dc=bed.resistance();
        const auto old=bed.current();
        auto test=n.trial(cmd);
        n.rollback();
        require(bed.resistance()==dc && old.aa==bed.current().aa,"trial changed admittance");
        auto r=n.trial(cmd);
        require(r.ports[1].fluxState.outflow==test.ports[1].fluxState.outflow,"tree retry");
        history.push_back({r.ports[1].fluxState.pressure-base.a,
                           paired?r.ports[2].fluxState.pressure-base.v:0.});
        n.commit();
        const auto& beat=n.regulationStates()[0].controller.beat();
        require(beat.updates==std::size_t(i/20),"bed cadence");
        if(i%20) require(bed.resistance()==dc && old.aa==bed.current().aa,"unrequested rebuild");
        else require(bed.resistance()!=dc && old.aa!=bed.current().aa,"missing load update");
        if(wk) {
            const auto& w=*bed.surrogate();
            const auto common=w.rp+w.rv;
            close(bed.resistance(),common+(initial-common)*beat.resistanceRatio());
            require(std::abs(n.network().volume()-volume0+w.ct*(w.pc-pc0))<1.e-16,"storage discontinuity");
        } else if(i%20==0) {
            const Tree tree(geometry(cfg,b),beat.applied);
            const auto w=weights(tree,paired,n.dt(),48);
            close(bed.resistance(),paired?1./tree.paired(0.).aa.real():tree.impedance(0.).real());
            close(bed.current().aa,w[0].aa);
            const double q=(base.a-base.v)/bed.resistance();
            Pair bias{q-w[0].aa*base.a-w[0].av*base.v,-q-w[0].av*base.a-w[0].vv*base.v};
            for(std::size_t j=1;j<=history.size();++j) {
                auto u=history[history.size()-j];
                bias.a+=w[j].aa*u.a+w[j].av*u.v;
                bias.v+=w[j].av*u.a+w[j].vv*u.v;
            }
            close(bias.a,bed.bias().a);
            if(paired) close(bias.v,bed.bias().v);
        }
    }
}

void longKernel() {
    Geometry g;
    g.cutoff=.001; g.leafR=2.e8;
    const Tree tree(g,1.05);
    const auto full=weights(tree,false,.001,5000);
    const auto shortKernel=regulatedWeights(tree,false,.001,5000);
    require(shortKernel.size()<full.size(),"no acceleration for rapidly decaying tree");
    double err=0.;
    for(std::size_t i=0;i<full.size();++i)
        err+=std::abs(full[i].aa-(i<shortKernel.size()?shortKernel[i].aa:0.));
    require(err*tree.impedance(0.).real()<1.e-8,"truncated CQ kernel mismatch");
    Geometry paired=g;
    paired.leafR=0.;
    const Tree pair(paired,.92);
    const auto longPair=weights(pair,true,.001,5000);
    const auto shortPair=regulatedWeights(pair,true,.001,5000);
    require(shortPair.size()<longPair.size(),"no acceleration for paired tree");
    double pairErr=0.;
    for(std::size_t i=0;i<longPair.size();++i) {
        const auto y=i<shortPair.size()?shortPair[i]:Y<double>{};
        pairErr+=std::max({std::abs(longPair[i].aa-y.aa),std::abs(longPair[i].av-y.av),
                           std::abs(longPair[i].vv-y.vv)});
    }
    require(pairErr/pair.paired(0.).aa.real()<1.e-8,"truncated paired CQ mismatch");
    g.root=g.cutoff;
    close(Tree(g,1.05).impedance(0.).real(),g.leafR+8*g.mu*g.lengthRatio/(pi*std::pow(g.root,3)*std::pow(1.05,4)));
    g.leafR=0.;
    const auto dc=Tree(g,1.05).paired(0.);
    close(1./dc.aa.real(),8*g.mu*(Tree::arterialLength(g.root)/std::pow(1.05,4)+14.54*g.root)/(pi*std::pow(g.root,4)));
}

void switches(const std::string& path) {
    auto cfg=caseFor(path+"/multiWK.yaml");
    cfg["microcirculation"]["beds"][0]["regulation"]=YAML::Load("{enabled: false}");
    require(Network(cfg).regulationStates().empty(),"local opt-out");
    cfg["microcirculation"]["beds"][0]["regulation"]=YAML::Load("{enabled: true, tau: 4, updateCycles: 7}");
    Network n(cfg);
    require(n.regulationStates()[0].controller.interval()==7,"per-bed override");
    cfg["regulation"]["enabled"]=false;
    require(Network(cfg).regulationStates().empty(),"master switch");
    cfg["regulation"]["enabled"]=true;
    cfg["solver"]["Period"]=.0001;
    rejected([&]{Network invalid(cfg);});
    cfg=caseFor(path+"/pairedMultiWK.yaml");
    auto spec=cfg["microcirculation"]["beds"][0];
    spec["sections"].push_back(YAML::Load("{R: 1.e8, C: 2.e-10, wa: 0.7, wv: 0.7}"));
    PairedWK pair(spec,.0004);
    pair.regulate(.8);
    close(pair.modes.back().section.R,1.e8);
    for(const auto& [s,w]:pair.modes)
        close(s.R,(s.parallel||w.a==w.v?1.:.8)*s.referenceR);
    for(auto s:cfg["microcirculation"]["beds"][0]["sections"]) s["wa"]=s["wv"].as<double>();
    rejected([&]{Network invalid(cfg);});
    cfg["regulation"]["enabled"]=false;
    require(Network(cfg).regulationStates().empty(),"disabled unregulated paired modes");
}
} // namespace

int main(int argc,char** argv) try {
    if(argc!=2) return 2;
    const std::string path=argv[1];
    schedule();
    storageCases(path);
    treeAndPaired(path+"/pairedMultiWK.yaml",true,true);
    treeAndPaired(path+"/pairedTree.yaml",true,false);
    treeAndPaired(path+"/singleTree.yaml",false,false);
    switches(path);
    longKernel();
    std::cout<<"peripheral regulation checks passed\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
