#include "eoncardio1d/Microcirculation.hpp"
#include <iostream>
using namespace eon::cardio1d;
using namespace eon::cardio1d::micro;

void require(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(why);
}
void closeTo(Complex x,Complex ref) {
    require(std::abs(x-ref)<1e-10*std::abs(ref),"frequency reference");
}
void spectra() {
    Geometry g;
    g.rho=1055.;g.mu=.0049;g.cutoff=.0003;g.exponent=2.33;g.asymmetry=.4048;
    const Tree tree(g);
    // Independent SciPy Bessel references, exp(+i omega t).
    closeTo(tree.impedance(0.),1.401035274520452e9);
    closeTo(tree.impedance({0.,2*pi}),{1.421378010437985e9,9.26605863734397e7});
    closeTo(tree.impedance({0.,20*pi}),{1.84718312740861e9,-4.63238846103146e8});
    closeTo(tree.impedance({0.,100*pi}),{1.398884404961091e9,-7.91323744232819e7});
    const Tree av(Geometry{});
    const auto dc=av.paired(0.);
    closeTo(1./dc.aa,1067463802.4961044);
    closeTo(dc.aa,-dc.av);closeTo(dc.vv,-dc.av);
    const auto ac=av.paired({0.,20*pi});
    closeTo(ac.aa,{2.5405745969748167e-9,-6.628008475847948e-10});
    closeTo(ac.av,{-6.43352613012425e-11,-6.106539719289973e-12});
    closeTo(ac.vv,{2.4580294049552104e-9,-4.697468680835245e-10});
    for(double f:{.001,.1,1.,3.,10.,50.,100.,1000.}) {
        const auto y=av.paired({0.,2*pi*f});
        require(y.aa.real()>0&&y.vv.real()>0&&y.aa.real()*y.vv.real()>=y.av.real()*y.av.real(),
                "nonpassive admittance");
    }
    g.strictMinimum=true;g.cutoff=.8*g.root;
    closeTo(Tree(g).impedance(0.),8*g.mu*g.lengthRatio/(pi*std::pow(g.root,3)));
    g.root=g.cutoff;g.leafR=1e8;
    closeTo(Tree(g).impedance(0.),g.leafR+8*g.mu*g.lengthRatio/(pi*std::pow(g.root,3)));
}
void storage(const std::string& path) {
    for(int count:{1,2,8,37}) {
        auto cfg=YAML::LoadFile(path);
        auto b=cfg["microcirculation"]["beds"][0];
        b["sections"]=YAML::Node(YAML::NodeType::Sequence);
        for(int i=0;i<count;++i) {
            YAML::Node t;
            t["R"]=1.4e9/count; t["C"]=1.e-10*count;
            t["I"]=i?1.e6/count:0.;
            b["sections"].push_back(t);
        }
        Network n(cfg);
        const std::array<PortCommand,1> commands{{{1,Control::outflow,-1.2e-6}}};
        for(int step=0;step<50;++step) {
            auto old=n.storage().front();
            const auto r=n.trial(commands);
            const auto flow=r.ports[1].fluxState.outflow;
            n.commit();
            require(n.storage()[0].sections.size()==std::size_t(count),"section count");
            double pressure=old.Pout+old.Rp*flow;
            for(int j=0;j<count;++j) {
                const auto& s=n.storage()[0].sections[j];
                const auto& prev=old.sections[j];
                require(std::abs(s.C*(s.p-prev.p)-n.dt()*(flow-s.q))<1e-20,"capacitor");
                require(std::abs(s.I*(s.q-prev.q)-n.dt()*(s.p-s.R*s.q))<1e-12,"inertance");
                pressure+=s.p;
            }
            require(std::abs(pressure-r.ports[1].fluxState.pressure)<1e-5,"pressure residual");
        }
    }
}
void replay(const std::string& path,bool paired) {
    auto cfg=YAML::LoadFile(path);
    cfg["microcirculation"]["steps"]=40;
    Network n(cfg);
    std::vector<PortCommand> c{{1,Control::outflow,-3.7e-7}};
    if(paired) c.push_back({4,Control::outflow,3.7e-7});
    const auto initial=n.network().volume();
    double change=0.;
    for(int i=0;i<40;++i) {
        const auto before=n.network().checkpointCommitted();
        auto r=n.trial(c);
        n.rollback();
        require(n.network().checkpointCommitted()==before,"rollback");
        auto x=n.trial(c);
        for(std::size_t k=0;k<x.ports.size();++k)
            require(x.ports[k].fluxState.outflow==r.ports[k].fluxState.outflow,"history drift");
        n.commit();
        if(paired) {
            const double qa=x.ports[1].fluxState.outflow,qv=x.ports[2].fluxState.outflow;
            require(qa>0.&&qv<0.,"flow signs");
            change+=n.dt()*(qa+qv);
            require(std::abs(n.network().volume()-initial+change)<1.e-16,"closed loop volume");
        }
    }
    if(paired) require(std::abs(change)>1e-12,"missing storage");
    if(!n.storage().size()) {
        bool rejected=false;
        try {n.trial(c);} catch(const std::out_of_range&) {rejected=true;}
        require(rejected&&!n.network().hasTrial(),"CQ history wrapped");
    }
}
void equivalent(const std::string& path) {
    auto direct=YAML::LoadFile(path+"/pairedTree.yaml");
    auto reduced=YAML::LoadFile(path+"/pairedMultiWK.yaml");
    direct["microcirculation"]["steps"]=200;
    Network tree(direct),wk(reduced);
    const auto& bed=wk.treeBeds()[0];
    const auto& model=*bed.surrogate();
    const Tree ref(Geometry{});
    closeTo(model.ct,ref.compliance());
    double dc=model.rp+model.rv;
    for(const auto& [s,w]:model.modes) if(!s.parallel) dc+=s.R*(w.a-w.v)*(w.a-w.v);
    closeTo(dc,1./ref.paired(0.).aa);
    // Rebuild the continuous two-port directly from the exported physical R,C,I.
    for(double freq:{.05,.8,1.25,4.55,9.75,16.21,37.5,50.}) {
        const Complex s(0.,2*pi*freq),common=1./(s*model.ct);
        Y<Complex> z{model.rp+common,common,model.rv+common};
        for(const auto& [t,w]:model.modes) {
            const auto v=1./(s*t.C+(t.parallel?1./t.R+1./(s*t.I):1./(t.R+s*t.I)));
            z=z+Y<Complex>{v*w.a*w.a,v*w.a*w.v,v*w.v*w.v};
        }
        const auto det=z.aa*z.vv-z.av*z.av;
        const auto y=ref.paired(s);
        const double error=std::norm(z.vv/det-y.aa)+2*std::norm(-z.av/det-y.av)+std::norm(z.aa/det-y.vv);
        require(error<.01*.01*(std::norm(y.aa)+2*std::norm(y.av)+std::norm(y.vv)),"two-port spectrum");
    }
    const auto initial=wk.network().volume();
    const double pc0=model.pc;
    for(int i=0;i<200;++i) {
        const double pump=3.7e-7+1.e-7*std::sin(2*pi*(i+.5)*wk.dt()/.8);
        std::vector<PortCommand> cmd{{1,Control::outflow,-pump},{4,Control::outflow,pump}};
        const auto x=tree.trial(cmd);
        const double prev=bed.surrogate()->pc;
        const auto test=wk.trial(cmd);
        wk.rollback();
        require(prev==bed.surrogate()->pc,"paired WK history rollback");
        const auto y=wk.trial(cmd);
        for(int j:{1,2}) {
            require(test.ports[j].fluxState.outflow==y.ports[j].fluxState.outflow,"paired WK replay");
            require(std::abs(x.ports[j].meanPressure-y.ports[j].meanPressure)<1.,"tree replacement pressure");
        }
        tree.commit();
        wk.commit();
        const auto& m=*bed.surrogate();
        require(std::abs(wk.network().volume()-initial+m.ct*(m.pc-pc0))<1.e-16,"two-port stored volume");
    }
}
void mixed(const std::string& path) {
    auto cfg=YAML::LoadFile(path+"/pairedTree.yaml");
    auto wk=YAML::LoadFile(path+"/multiWK.yaml");
    auto vessel=wk["network"][0];
    vessel["sn"]=5; vessel["tn"]=6; vessel["label"]="extra";
    cfg["network"].push_back(vessel);
    auto b=wk["microcirculation"]["beds"][0];
    b["artery"]=6;
    auto m=cfg["microcirculation"];
    m["beds"].push_back(b);
    m["steps"]=20;
    m["beds"][0]["strictMinimum"]=true;
    Network n(cfg);
    std::vector<PortCommand> commands{{4,Control::outflow,3.e-7},{5,Control::outflow,-1.e-6},
                                      {1,Control::outflow,-3.e-7}};
    for(int i=0;i<20;++i) {
        n.trial(commands);
        n.commit();
    }
    m["beds"].push_back(b);
    bool rejected=false;
    try { Network invalid(cfg); } catch(const std::invalid_argument&) {rejected=true;}
    require(rejected,"duplicate port accepted");
}
int main(int argc,char** argv) try {
    if(argc!=2) return 2;
    const std::string path=argv[1];
    spectra();
    equivalent(path);
    mixed(path);
    storage(path+"/multiWK.yaml");
    replay(path+"/multiWK.yaml",false);
    replay(path+"/singleTree.yaml",false);
    replay(path+"/pairedTree.yaml",true);
    std::cout<<"microcirculation checks passed\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
