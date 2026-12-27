#pragma once
#include "CoupledNetwork.hpp"
#include "RegulationConfig.hpp"
#include "StructuredTree.hpp"
#include <yaml-cpp/yaml.h>
#include <optional>

namespace eon::cardio1d::micro {
inline Geometry geometry(const YAML::Node& cfg,const YAML::Node& b) {
    const bool paired=b["type"].as<std::string>()=="pairedTree";
    Geometry g;
    g.rho=cfg["blood"]["rho"].as<double>();
    g.mu=cfg["blood"]["mu"].as<double>();
    g.root=b["root"].as<double>();
    g.cutoff=b["cutoff"].as<double>();
    g.strictMinimum=b["strictMinimum"].as<bool>(false);
    g.exponent=b["expo"].as<double>(paired?2.76:2.7);
    g.asymmetry=b["asym"].as<double>(paired?.41:.4048);
    g.arterialEhR=b["arterialEhR"].as<double>(g.arterialEhR);
    g.venousEhR=b["venousEhR"].as<double>(g.venousEhR);
    g.lengthRatio=b["lengthRatio"].as<double>(g.lengthRatio);
    g.k1=b["fa1"].as<double>(g.k1);
    g.k2=b["fa2"].as<double>(g.k2);
    g.k3=b["fa3"].as<double>(g.k3);
    g.leafR=b["leafR"].as<double>(0.);
    return g;
}

struct Section {
    double R=0.,C=0.,I=0.,p=0.,q=0.;
    bool parallel=false; // C || I || R, no DC drop
    double referenceR=R;
    // Backward Euler elimination, includes the I=0 RCR limit.
    std::pair<double,double> affine(double h) const {
        if(!positive(R)||!positive(C)||!std::isfinite(I)||I<0.||!positive(h))
            throw std::invalid_argument("invalid storage section");
        if(parallel) {
            if(!positive(I)) throw std::invalid_argument("parallel storage needs I>0");
            const double a=1./(C/h+1./R+h/I);
            return {a,a*(C*p/h-q)};
        }
        const double d=I+h*R, den=C*d+h*h;
        return {h*d/den,(C*d*p-h*I*q)/den};
    }
    void advance(double h,double flow) {
        const auto [a,b]=affine(h);
        p=a*flow+b;
        q=parallel?q+h*p/I:(I*q+h*p)/(I+h*R);
        if(!std::isfinite(q)||!std::isfinite(p)) throw std::runtime_error("invalid storage state");
    }
};
struct Load {
    std::size_t port;
    double Rp=0.,Pout=0.;
    std::vector<Section> sections;
    double referenceRp=Rp;
    double resistance() const {
        double dc=Rp;
        for(const auto& s:sections) dc+=s.R;
        return dc;
    }
    void regulate(double ratio) {
        if(sections.empty()) Rp=referenceRp*ratio; // pure R
        for(auto& s:sections) s.R=s.referenceR*ratio;
        if(!positive(resistance())) throw std::runtime_error("invalid regulated WK resistance");
    }
    PortCommand command(std::size_t node,double h) const {
        double z=Rp,p=Pout;
        for(const auto& section:sections) {
            const auto [a,b]=section.affine(h);
            z+=a; p+=b;
        }
        return {node,Control::impedance,p,z};
    }
};

// Shared single-ended parser for external coupling and ordinary 1D runs.
// Keep Rp/Rd here inside a bed: network.Rp and network.Rd are vessel radii.
inline Load singleLoad(const YAML::Node& b,std::size_t port,double h,double pa) {
    const auto type=b["type"].as<std::string>();
    if(b["vein"]||b["Rv"]||b["Ctotal"]) throw std::invalid_argument("paired load needs two external ports");
    const double rp=type=="R"?b["R"].as<double>():type=="RC"?0.:b["Rp"].as<double>();
    Load load{port,rp,b["Pout"].as<double>(),{}};
    if(!std::isfinite(rp)||rp<0.||!std::isfinite(load.Pout)||!std::isfinite(pa))
        throw std::invalid_argument("invalid terminal resistance or pressure");
    if(type=="multiWK") {
        if(!b["sections"].IsSequence()||!b["sections"].size()) throw std::invalid_argument("invalid multiWK");
        for(const auto& t:b["sections"]) {
            if(t["parallel"].as<bool>(false)||t["wa"]||t["wv"]) throw std::invalid_argument("paired mode without vein");
            load.sections.push_back({t["R"].as<double>(),t["C"].as<double>(),t["I"].as<double>(0.)});
        }
    } else {
        if(b["sections"]) throw std::invalid_argument("sections require multiWK");
        if(type=="RC" || type=="RCR" || type=="RCRL") {
            const double inertance=type=="RCRL"?b["I"].as<double>():0.;
            if(type=="RCRL" && !positive(inertance)) throw std::invalid_argument("RCRL requires I>0");
            load.sections.push_back({b["Rd"].as<double>(),b["C"].as<double>(),inertance});
        } else if(type!="R") throw std::invalid_argument("unknown single-ended WK type");
    }
    const double resistance=load.resistance();
    if(!positive(resistance)) throw std::invalid_argument("invalid terminal DC resistance");
    for(auto& s:load.sections) {
        s.affine(h);
        s.q=(pa-load.Pout)/resistance;
        s.p=s.R*s.q;
    }
    return load;
}

struct Pair { double a=0.,v=0.; };
// Same signed outflow convention on both ports. Branch j sees w_j^T q
// and contributes w_j p_j to the pressure vector (power-preserving).
struct PairedWK {
    struct Mode { Section section; Pair w; };
    std::vector<Mode> modes;
    double rp,rv,ct,pc,h;
    Y<double> y;
    Pair intercept;

    PairedWK(const YAML::Node& b,double dt):rp(b["Rp"].as<double>()),rv(b["Rv"].as<double>()),
        ct(b["Ctotal"].as<double>()),h(dt) {
        if(!positive(rp)||!positive(rv)||!positive(ct)||!b["sections"].IsSequence()||!b["sections"].size())
            throw std::invalid_argument("invalid paired multiWK");
        double rt=rp+rv;
        for(const auto& t:b["sections"]) {
            Section s{t["R"].as<double>(),t["C"].as<double>(),t["I"].as<double>(0.),
                      0.,0.,t["parallel"].as<bool>(false)};
            const double a=t["wa"].as<double>(),v=t["wv"].as<double>();
            if(!s.parallel) rt+=s.R*(a-v)*(a-v);
            modes.push_back({s,{a,v}});
        }
        if(!positive(rt)) throw std::invalid_argument("invalid paired multiWK resistance");
        rebuildAdmittance();
        const double pa=b["Pa0"].as<double>(),pv=b["Pv0"].as<double>();
        const double flow=(pa-pv)/rt;
        pc=pa-rp*flow;
        for(auto& [s,w]:modes) {
            s.q=(w.a-w.v)*flow;
            s.p=s.parallel?0.:s.R*s.q;
            pc-=w.a*s.p;
        }
        refresh();
    }
    double resistance() const {
        double dc=rp+rv;
        for(const auto& [s,w]:modes) if(!s.parallel) dc+=s.R*(w.a-w.v)*(w.a-w.v);
        return dc;
    }
    void rebuildAdmittance() {
        Y<double> z{rp+h/ct,h/ct,rv+h/ct};
        for(const auto& [s,w]:modes) {
            const double k=s.affine(h).first;
            z=z+Y<double>{k*w.a*w.a,k*w.a*w.v,k*w.v*w.v};
        }
        const double det=z.aa*z.vv-z.av*z.av;
        if(!positive(det)) throw std::invalid_argument("invalid paired multiWK coefficients");
        y={z.vv/det,-z.av/det,z.aa/det};
    }
    void regulate(double ratio) {
        // Preserve pc, branch pressures, inertial flows and common-mode volume.
        for(auto& [s,w]:modes) if(!s.parallel && w.a!=w.v) s.R=s.referenceR*ratio;
        if(!positive(resistance())) throw std::runtime_error("invalid regulated paired WK resistance");
        rebuildAdmittance();
        refresh();
    }
    void refresh() {
        Pair p{pc,pc};
        for(const auto& [s,w]:modes) {
            const double b=s.affine(h).second;
            p.a+=b*w.a; p.v+=b*w.v;
        }
        intercept={-y.aa*p.a-y.av*p.v,-y.av*p.a-y.vv*p.v};
        if(!std::isfinite(intercept.a)||!std::isfinite(intercept.v))
            throw std::runtime_error("nonfinite paired multiWK state");
    }
    void advance(Pair flow) {
        pc+=h*(flow.a+flow.v)/ct;
        for(auto& [s,w]:modes) s.advance(h,w.a*flow.a+w.v*flow.v);
        refresh();
    }
};

class Bed {
    std::optional<PairedWK> reduced,next;
    std::vector<Y<double>> kernel;
    std::vector<Pair> history;
    Pair initial;
    double steady,dcResistance=0.;
    std::size_t horizon=0;
    std::optional<Geometry> regulatedGeometry;
    bool compact=false;
    std::vector<Y<double>> nextKernel;
    double nextResistance=0.;
public:
    std::size_t artery,vein; // indices in network.ports(), equal for single-ended
    Bed(std::size_t a,std::size_t v,const YAML::Node& b,double dt)
      : reduced(std::in_place,b,dt),steady(0.),artery(a),vein(v) {}
    void prepare(Pair flow) {
        nextKernel.clear();  // discard any aborted multi-bed update
        if(reduced) { next=reduced; next->advance(flow); }
    }
    const PairedWK* surrogate() const {return reduced?&*reduced:nullptr;}
    Bed(std::size_t a,std::size_t v,const Tree& tree,Pair base,double dt,std::size_t steps,
        std::optional<Geometry> regulated=std::nullopt,bool compactHistory=false)
      : kernel(compactHistory?regulatedWeights(tree,a!=v,dt,steps):weights(tree,a!=v,dt,steps)),
        initial(base),horizon(steps),regulatedGeometry(regulated),compact(compactHistory),artery(a),vein(v) {
        const double conductance=a==v?1./tree.impedance(0.).real():tree.paired(0.).aa.real();
        steady=(base.a-base.v)*conductance;
        dcResistance=1./conductance;
        if(!std::isfinite(steady)||!positive(dcResistance)||!positive(kernel[0].aa))
            throw std::invalid_argument("invalid bed state");
        history.reserve(steps);
    }
    double resistance() const {return reduced?reduced->resistance():dcResistance;}
    void prepareRegulation(const regulation::Beat& beat,double dt) {
        if(reduced) {
            next->regulate(beat.resistanceRatio());
            return;
        }
        const Tree tree(regulatedGeometry.value(),beat.applied);
        const bool pair=artery!=vein;
        nextResistance=pair?1./tree.paired(0.).aa.real():tree.impedance(0.).real();
        nextKernel=compact?regulatedWeights(tree,pair,dt,horizon):weights(tree,pair,dt,horizon);
        if(!positive(nextResistance)||!positive(nextKernel.front().aa)||
           !std::isfinite((initial.a-initial.v)/nextResistance))
            throw std::runtime_error("invalid regulated tree admittance");
    }
    Y<double> current() const {return reduced?reduced->y:kernel.front();}
    // q = bias + Y0 * p. Initialise the entire prehistory at the DC solution.
    Pair bias() const {
        if(reduced) return reduced->intercept;
        if(history.size()>=horizon) throw std::out_of_range("increase microcirculation.steps");
        const auto y=current();
        Pair q{steady-y.aa*initial.a-y.av*initial.v,-steady-y.av*initial.a-y.vv*initial.v};
        const auto lags=std::min(history.size(),kernel.size()-1);
        for(std::size_t j=1;j<=lags;++j) {
            const auto& p=history[history.size()-j];
            const auto& w=kernel[j];
            q.a+=w.aa*p.a+w.av*p.v;
            q.v+=w.av*p.a+w.vv*p.v;
        }
        return q;
    }
    void record(Pair p) {
        if(reduced) reduced.swap(next);
        else {
            history.push_back({p.a-initial.a,p.v-initial.v});
            if(!nextKernel.empty()) {
                // Frozen-geometry approximation: reuse all accepted pressure
                // deviations, including the last step under the old load.
                kernel.swap(nextKernel);
                nextKernel.clear();
                dcResistance=nextResistance;
                steady=(initial.a-initial.v)/dcResistance;
            }
        }
    }
};

struct RegulatedOutlet {
    std::size_t node,port,index;
    bool singleWK;
    regulation::Controller controller;
    double initialResistance;
    bool beatComplete=false;
};

// One native CFL step. Node IDs are one-based as in the network YAML.
// The caller supplies commands only for the remaining external (e.g. heart) ports.
class Network {
    CoupledNetwork net;
    double h;
    std::vector<Load> loads,pending;
    std::vector<Bed> beds;
    std::vector<Pair> pressures;
    std::vector<RegulatedOutlet> controls,nextControls;
    std::size_t accepted=0;
    bool prepared=false;
public:
    explicit Network(const YAML::Node& cfg):net(cfg),h(cfg["microcirculation"]["dt"].as<double>()) {
        const auto m=cfg["microcirculation"];
        if(!positive(h)||!m["beds"].IsSequence()||!m["beds"].size())
            throw std::invalid_argument("invalid microcirculation dt/beds");
        const auto global=regulation::settings(cfg["regulation"]);
        const double period=global.enabled?configValue(cfg["solver"],"Period",1.,"solver"):1.;
        std::vector<bool> used(net.ports().size());
        auto take=[&](std::size_t id,End end) {
            for(std::size_t i=0;i<used.size();++i) {
                const auto& p=net.ports()[i];
                if(p.node==id && p.end==end && !used[i]) { used[i]=true;return i; }
            }
            throw std::invalid_argument("unknown, reversed or duplicate microvascular port");
        };
        for(const auto& b:m["beds"]) {
            const auto type=b["type"].as<std::string>();
            const auto a=take(b["artery"].as<std::size_t>(),End::outlet);
            const double pa=b["Pa0"].as<double>();
            if(!std::isfinite(pa)) throw std::invalid_argument("invalid initial pressure");
            const auto control=regulation::settings(b["regulation"],global,true);
            if(control.enabled && h>period)
                throw std::invalid_argument("regulation requires microcirculation.dt <= solver.Period");
            auto attach=[&](bool singleWK,double pv) {
                if(!control.enabled) return;
                const auto index=(singleWK?loads.size():beds.size())-1;
                const double resistance=singleWK?loads.back().resistance():beds.back().resistance();
                if(!positive(resistance)) throw std::invalid_argument("invalid regulation reference resistance");
                if(!singleWK) {
                    const auto* wk=beds.back().surrogate();
                    if(wk && resistance<=wk->rp+wk->rv)
                        throw std::invalid_argument("paired multiWK regulation needs a distal DC resistance mode");
                }
                controls.push_back({net.ports()[a].node,a,index,singleWK,
                    regulation::Controller(control,period,(pa-pv)/resistance),resistance});
            };
            if(type=="multiWK" && b["vein"]) {
                const auto v=take(b["vein"].as<std::size_t>(),End::inlet);
                beds.emplace_back(a,v,b,h);
                attach(false,b["Pv0"].as<double>());
                continue;
            }
            if(type=="R" || type=="RC" || type=="RCR" || type=="RCRL" || type=="multiWK") {
                loads.push_back(singleLoad(b,a,h,pa));
                attach(true,loads.back().Pout);
                continue;
            }
            const bool paired=type=="pairedTree";
            if(!paired && type!="singleTree") throw std::invalid_argument("unknown microvascular bed type");
            if(!paired && b["vein"]) throw std::invalid_argument("singleTree cannot have a vein");
            const auto v=paired?take(b["vein"].as<std::size_t>(),End::inlet):a;
            const Geometry g=geometry(cfg,b);
            const double pv=b[paired?"Pv0":"Pout"].as<double>();
            beds.emplace_back(a,v,Tree(g),Pair{pa,pv},h,m["steps"].as<std::size_t>(),
                              control.enabled?std::optional<Geometry>(g):std::nullopt,
                              configValue(b,"compactHistory",control.enabled,"microcirculation.beds"));
            attach(false,pv);
        }
        pressures.resize(beds.size());
        nextControls.reserve(controls.size());
    }
    const CoupledNetwork& network() const { return net; }
    const auto& treeBeds() const {return beds;}
    const auto& storage() const { return loads; }
    const auto& regulationStates() const { return controls; }
    double resistance(const RegulatedOutlet& c) const {
        return c.singleWK?loads.at(c.index).resistance():beds.at(c.index).resistance();
    }
    double dt() const { return h; }
    void rollback() noexcept { net.rollback(); prepared=false; }
    void commit() {
        if(!prepared||!net.hasTrial()) throw std::logic_error("no prepared microvascular step");
        // A Newton retry or rejected trial must never build a new tree.
        // Finish all fallible work on candidates before changing any history.
        try {
            for(const auto& c:nextControls) {
                const auto& beat=c.controller.beat();
                if(!c.beatComplete||!beat.updated) continue;
                if(c.singleWK) pending[c.index].regulate(beat.resistanceRatio());
                else beds[c.index].prepareRegulation(beat,h);
            }
        } catch(...) { rollback(); throw; }
        // All history vectors were reserved for the full horizon at construction.
        for(std::size_t i=0;i<beds.size();++i) beds[i].record(pressures[i]);
        loads.swap(pending);
        controls.swap(nextControls);
        ++accepted;
        net.commitPrepared();
        prepared=false;
    }
    StepResult trial(std::span<const PortCommand> external) {
        rollback();
        if(h>net.maxDt()) throw std::runtime_error("microvascular dt exceeds CFL, reduce dt and rebuild kernel");
        std::vector<PortCommand> cmd(external.begin(),external.end());
        for(const auto& l:loads) cmd.push_back(l.command(net.ports()[l.port].node,h));
        std::vector<Pair> bias;
        const auto first=cmd.size();
        for(const auto& b:beds) {
            const auto c=b.bias();
            bias.push_back(c);
            const auto a=net.ports()[b.artery].node;
            if(b.artery==b.vein) cmd.push_back({a,Control::impedance,-c.a/b.current().aa,1./b.current().aa});
            else {
                cmd.push_back({a,Control::outflow,0.});
                cmd.push_back({net.ports()[b.vein].node,Control::outflow,0.});
            }
        }
        try {
            // Explicit FV interior is frozen throughout the trial. Thus J is
            // block diagonal with one independent 2x2 block per paired bed.
            for(int it=0;it<20;++it) {
                auto r=net.trialStep(h,cmd);
                if(r.substeps!=1 || !std::isfinite(r.volumeResidual)||std::abs(r.volumeResidual)>1.e-14)
                    throw std::runtime_error("invalid native volume balance");
                std::size_t k=first;
                bool converged=true;
                for(std::size_t j=0;j<beds.size();++j) {
                    const auto& b=beds[j];
                    const auto& a=r.ports.at(b.artery).fluxState;
                    const auto& v=r.ports.at(b.vein).fluxState;
                    pressures[j]={a.pressure,v.pressure};
                    const auto y=b.current();
                    const double ra=a.outflow-bias[j].a-y.aa*a.pressure-y.av*v.pressure;
                    if(b.artery==b.vein) {
                        if(!std::isfinite(ra)||std::abs(ra)>1.e-13) throw std::runtime_error("single tree residual");
                        ++k; continue;
                    }
                    const double rv=v.outflow-bias[j].v-y.av*a.pressure-y.vv*v.pressure;
                    if(!std::isfinite(ra)||!std::isfinite(rv)) throw std::runtime_error("nonfinite tree residual");
                    if(std::max(std::abs(ra),std::abs(rv))>1.e-15) {
                        const double A=1.-y.aa*a.dPressureDOutflow,B=-y.av*v.dPressureDOutflow;
                        const double C=-y.av*a.dPressureDOutflow,D=1.-y.vv*v.dPressureDOutflow;
                        const double det=A*D-B*C;
                        if(!positive(det)) throw std::runtime_error("singular bed tangent");
                        cmd[k].value+=(B*rv-D*ra)/det;
                        cmd[k+1].value+=(C*ra-A*rv)/det;
                        converged=false;
                    }
                    k+=2;
                }
                if(!converged) continue;
                for(auto& b:beds)
                    b.prepare({r.ports[b.artery].fluxState.outflow,r.ports[b.vein].fluxState.outflow});
                pending=loads;
                for(auto& l:pending) {
                    const auto& f=r.ports.at(l.port).fluxState;
                    double p=l.Pout+l.Rp*f.outflow;
                    for(auto& s:l.sections) { s.advance(h,f.outflow); p+=s.p; }
                    if(!std::isfinite(p)||std::abs(p-f.pressure)>1.e-5)
                        throw std::runtime_error("storage pressure mismatch");
                }
                nextControls=controls;
                for(auto& c:nextControls) {
                    const auto& f=r.ports[c.port].fluxState;
                    // Integer time indexing avoids cumulative phase drift.
                    c.beatComplete=c.controller.observe(accepted*h,(accepted+1)*h,f.outflow,f.pressure);
                }
                prepared=true;
                return r;
            }
            throw std::runtime_error("paired tree Newton failed");
        } catch(...) { rollback();throw; }
    }
};
} // namespace eon::cardio1d::micro
