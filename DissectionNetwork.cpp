#include "eoncardio1d/DissectionNetwork.hpp"
#include "eoncardio1d/DissectionFriction.hpp"
#include "eoncardio1d/ShockFlux.hpp"
#include "DissectionInput.hpp"
#include "DissectionBalance.hpp"
#include "DissectionClock.hpp"
#include "DissectionEnergy.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <sstream>

namespace eon::cardio1d::dissection {
namespace {
using input::keys;
using input::require;
using input::Signal;
using input::finite;

struct Load {
    double r1, r2, capacitance, downstream;
};
struct Port {
    int node{};
    std::optional<Signal> terminal;
    std::optional<std::size_t> load;
    double resistance{}, loss{};
    Connection at(double phase, std::span<const double> pc, std::span<const Load> loads) const {
        Connection c{node,std::nullopt,resistance,loss};
        if (terminal) c.terminal=terminal->at(phase);
        if (load) c.terminal=Boundary{Kind::resistance,pc[*load],loads[*load].r1};
        return c;
    }
};
struct Block {
    Segment segment;
    std::array<std::string,2> names;
    std::array<Port,2> left{},right{};
    std::size_t offset{};
    bool paired() const { return !names[1].empty(); }
    int size() const { return paired() ? 2 : 1; }
};
struct Fields {
    std::vector<std::vector<State>> cells;
    std::vector<double> pc;
    std::vector<ZielkeFriction> friction;
    std::vector<NodeTransfer> openings; // present if any node tear has inertia
};
struct Stage {
    std::vector<Rates> rates;
    std::vector<double> distal, dpc;
    std::vector<Face> faces;
    JunctionSolution junction;
    double limit=std::numeric_limits<double>::infinity();
};
struct OpeningEnergy {
    double work, loss, change, quadrature;
};
OpeningEnergy openingEnergy(const NodeTear& hole, NodeTransfer start, NodeTransfer end, double dt) {
    const auto [h0,q0]=start;
    const auto [h1,q1]=end;
    if (hole.inertance==0.)
        return {.5*dt*(h0*q0+h1*q1),.5*dt*(hole.loss(q0)*q0+hole.loss(q1)*q1),0.,0.};
    // The implicit opening equation uses mean head times mean flow.
    // The FV endpoint trapezoid differs by dt*dH*dQ/4.
    const double flux=.5*(q0+q1);
    return {.5*dt*flux*(h0+h1), .5*dt*flux*(hole.loss(q0)+hole.loss(q1)),
            hole.inertance*flux*(q1-q0), .25*dt*(h1-h0)*(q1-q0)};
}

struct CycleFlow {
    long double forward{},reverse{},pressure{};
    double minimum=std::numeric_limits<double>::infinity();
    double maximum=-std::numeric_limits<double>::infinity();
    void add(double q, double p, double weight) {
        forward+=weight*std::max(0.,q);
        reverse+=weight*std::max(0.,-q);
        pressure+=weight*p;
        minimum=std::min(minimum,q);
        maximum=std::max(maximum,q);
    }
};

shockfv::Law artery(const Segment& seg, std::size_t j) {
    const auto& m=seg.material[j];
    return {m.a0[0],m.beta[0],m.reference[0],seg.rho};
}
Trace interior(const Block& block, std::size_t j, const State& u) {
    if (block.paired()) return {response(block.segment.material[j],u.a).p,u.q};
    return {{artery(block.segment,j).p(u.a[0]),0.},u.q};
}

double limited(double a, double b, double c, double l, double dx, double r) {
    if (!((a<b && b<c) || (a>b && b>c))) return 0.;
    const double dl=.5*(l+dx), dr=.5*(dx+r);
    const double slope=((b-a)*dr/dl+(c-b)*dl/dr)/(dl+dr);
    return std::copysign(std::min({std::abs(b-a),std::abs(c-b),.5*dx*std::abs(slope)}),slope);
}

// Unpaired vessels carry a single physical (A,Q) field. Reuse the native
// arterial flux and the two-material Riemann problem at inhomogeneous faces.
Rates ordinary(const Segment& seg, std::span<const State> u, Trace left, Trace right,
               const ZielkeFriction* wall) {
    const auto& g=seg.grid;
    const auto n=g.size();
    Rates out;
    out.rhs.resize(n);
    out.stepLimit=std::numeric_limits<double>::infinity();
    out.inlet=left.q;
    out.outlet=right.q;
    std::vector<double> p(n),speed(n);
    std::vector<Trace> means;
    if (seg.totalHead) means.reserve(n);
    for (std::size_t j=0; j<n; ++j) {
        const auto law=artery(seg,j);
        const shockfv::U v{u[j].a[0],u[j].q[0]};
        if (!shockfv::valid(v) || !(std::abs(v.u())<law.c(v.a)))
            throw std::domain_error("network: invalid or supercritical arterial state");
        p[j]=law.p(v.a);
        speed[j]=law.radius(v);
        if (seg.totalHead) means.push_back({{p[j],0.},u[j].q});
    }
    std::vector<detail::HeadCell> reconstructed;
    if (seg.totalHead) reconstructed=detail::reconstructHead(seg,u,means,1,wall);
    auto trace = [](shockfv::Law law, Trace t) {
        return shockfv::U{shockfv::inverse(law,t.p[0]),t.q[0]};
    };
    const auto upstream=artery(seg,0);
    const auto entry=trace(upstream,left);
    shockfv::U inflow=upstream.flux(entry), prev{};
    speed[0]=std::max(speed[0],upstream.radius(entry));
    for (std::size_t j=0; j<n; ++j) {
        const auto law=artery(seg,j);
        shockfv::U l{u[j].a[0],u[j].q[0]},r=l;
        if (seg.totalHead) {
            l=trace(law,reconstructed[j].left);
            r=trace(law,reconstructed[j].right);
            speed[j]=std::max({speed[j],law.radius(l),law.radius(r)});
        } else if (seg.secondOrder && j && j+1<n) {
            const double dp=limited(p[j-1],p[j],p[j+1],g.dx(j-1),g.dx(j),g.dx(j+1));
            const double dq=limited(u[j-1].q[0],u[j].q[0],u[j+1].q[0],g.dx(j-1),g.dx(j),g.dx(j+1));
            if (std::min(p[j]-dp,p[j]+dp)>law.pe-law.k) {
                const shockfv::U a{shockfv::inverse(law,p[j]-dp),l.q-dq};
                const shockfv::U b{shockfv::inverse(law,p[j]+dp),r.q+dq};
                if (std::abs(a.u())<law.c(a.a) && std::abs(b.u())<law.c(b.a)) {
                    l=a;
                    r=b;
                }
            }
        }
        if (j) {
            const auto ml=artery(seg,j-1);
            const auto face=shockfv::numerical(prev,l,ml,law,shockfv::Flux::godunov);
            const auto diff=(1./g.dx(j-1))*(inflow-face.l);
            out.rhs[j-1].a[0]=diff.a;
            out.rhs[j-1].q[0]=diff.q;
            speed[j-1]=std::max(speed[j-1],face.speed);
            speed[j]=std::max(speed[j],face.speed);
            inflow=face.r;
        }
        prev=r;
    }
    const auto downstream=artery(seg,n-1);
    const auto exit=trace(downstream,right);
    const auto diff=(1./g.dx(n-1))*(inflow-downstream.flux(exit));
    out.rhs[n-1].a[0]=diff.a;
    out.rhs[n-1].q[0]=diff.q;
    speed[n-1]=std::max(speed[n-1],downstream.radius(exit));
    for (std::size_t j=0; j<n; ++j) {
        const double drag=seg.dragAt(j,0)/u[j].a[0];
        if (!seg.totalHead) out.rhs[j].q[0]-=drag*u[j].q[0];
        else if (drag>0. || wall) {
            const auto law=artery(seg,j);
            const auto a=trace(law,reconstructed[j].steadyL);
            const auto b=trace(law,reconstructed[j].steadyR);
            out.rhs[j].q[0]+=(law.flux(b).q-law.flux(a).q)/g.dx(j)+reconstructed[j].restore[0];
            speed[j]=std::max({speed[j],law.radius(a),law.radius(b)});
        }
        out.stepLimit=std::min(out.stepLimit,1./(speed[j]/g.dx(j)+drag));
    }
    return out;
}

// Convert the legacy uniform spacing and tapered-radius syntax before
// checking the two actual axial grids. Never interpolate one lumen onto another.
YAML::Node vesselInput(const YAML::Node& source, double sigma) {
    keys(source,{"label","sn","tn","L","M","dx","xLists","RLists","hLists","A0","R0","Rp","Rd",
                 "beta","E","h0","hR","Pd","Pext","Pinit","Qinit","gamma_profile","wall_kernel","inlet","outlet",
                 "R_proximal","R_distal","loss_proximal","loss_distal","inlet file","outletType",
                 "R1","R2","R_TOT","Cc","Pout","PcInit","ff1","ff2","ff3","inlet_impedance_matching",
                 "radiusType","vesselType"});
    auto v=YAML::Clone(source);
    require(configValue(v,"vesselType",std::string("artery"),"vessel")=="artery",
            "expected a 1D arterial vessel");
    if (v["dx"]) {
        require(!v["M"] && !v["xLists"],"dx cannot override M or xLists");
        const double length=finite(v["L"]), target=finite(v["dx"]);
        const double count=length/target;
        require(length>0. && target>0. && count>0. && count<std::numeric_limits<int>::max(),
                "invalid vessel dx or L");
        const double rounded=std::round(count);
        v["M"]=static_cast<int>(std::abs(count-rounded)<=16.*std::numeric_limits<double>::epsilon()*count ?
                                rounded : std::ceil(count));
    }
    if (!v["M"] && !v["xLists"]) {
        const double count=finite(v["L"])/.001;
        require(count>0. && count<std::numeric_limits<int>::max(),"invalid vessel length");
        v["M"]=static_cast<int>(std::ceil(count));
    }
    const auto x=input::faces(v);
    const bool olufsen=!v["E"] && !v["beta"];
    const auto taper=configValue(v,"radiusType",std::string("linear"),"vessel");
    const bool exponential=taper=="EXP" || taper=="exp" || taper=="exponential" || taper=="EXPONENTIAL";
    require(exponential || taper=="linear" || taper=="LINEAR","invalid radiusType");
    if (v["Rp"] || v["Rd"]) {
        require(!v["R0"] && !v["A0"] && !v["RLists"],"ambiguous taper");
        const double a=finite(v["Rp"]), b=finite(v["Rd"]);
        require(a>0. && b>0. && x.back()>x.front(),"invalid taper");
        std::vector<double> r;
        for (std::size_t j=1; j<x.size(); ++j) {
            const double t=(.5*(x[j]+x[j-1])-x.front())/(x.back()-x.front());
            r.push_back(olufsen || exponential ? a*std::pow(b/a,t) : std::lerp(a,b,t));
        }
        v["R0"]=r;
    }
    auto radius=[&] {
        if (v["RLists"]) return input::faceMeans(v["RLists"],x.size()-1);
        if (v["R0"]) return input::field(v["R0"],x.size()-1);
        require(v["A0"].IsDefined(),"missing vessel radius or area");
        auto a=input::field(v["A0"],x.size()-1);
        for (auto& value : a) value=std::sqrt(value/std::numbers::pi);
        return a;
    };
    if (olufsen) {
        require(v["R0"] || v["RLists"],"specify beta or E for an A0 input");
        const double f1=configValue(v,"ff1",1.99925e6,"wall"), f2=configValue(v,"ff2",-2252.67,"wall");
        const double f3=configValue(v,"ff3",86525.1,"wall");
        std::vector<double> beta;
        for (double r : radius()) beta.push_back((f1*std::exp(f2*r)+f3)/(1.-sigma*sigma));
        v["beta"]=beta;
    } else require(!v["ff1"] && !v["ff2"] && !v["ff3"],"conflicting wall stiffness");
    if (v["E"] && !v["h0"] && !v["hR"] && !v["hLists"]) {
        // Same default thickness function as Artery::computeThickness.
        auto thickness=radius();
        for (auto& r : thickness) r*=.2802*std::exp(-505.3*r)+.1324*std::exp(-11.14*r);
        v["h0"]=thickness;
    }
    require(!configValue(v,"inlet_impedance_matching",false,"vessel"),"explicit WK parameters required");
    return v;
}
} // namespace

struct Network::Impl {
    std::vector<Block> blocks;
    std::vector<Load> loads;
    std::vector<NodeTear> nodeTears;
    std::map<int,Signal> nodeBoundaries;
    Fields fields;
    std::set<double> knots;
    std::filesystem::path directory;
    double rho{}, mu{}, sigma{}, period{}, cfl{}, cap{}, now{};
    int cycles{}, writeEvery{}, firstCycle{};
    input::OutputGrid samplesGrid;
    bool secondOrder{}, unsteady{}, totalHead{}, energyAudit{};
    int lastNode=0;
    std::size_t steps=0;
    struct Record {
        NetworkStep stats;
        Stage initial, predicted;
    };

    explicit Impl(const YAML::Node&, std::filesystem::path);
    Port port(const YAML::Node&, bool left, double p0);
    void append(const std::array<YAML::Node,2>&, const YAML::Node* pair);
    Pair phaseAndNextKnot(double t) const;
    Stage boundaries(const Fields&, double t, double dt=0.) const;
    BranchSample branch(const Stage&, std::size_t index, int lane) const;
    Stage stage(const Fields&, double t, double dt=0.) const;
    void check(const Fields&) const;
    void accountStage(EnergyBudget&, const Stage&, const Fields&, double weight) const;
    Record step(double maxDt);
    double volume(const Fields&) const;
    std::vector<NetworkSample> samples() const;
    void write(const std::filesystem::path&);
};

Port Network::Impl::port(const YAML::Node& v, bool left, double p0) {
    Port port;
    port.node=v[left ? "sn" : "tn"].as<int>();
    port.resistance=configValue(v,left ? "R_proximal" : "R_distal",0.,"vessel");
    port.loss=configValue(v,left ? "loss_proximal" : "loss_distal",0.,"vessel");
    const auto bc=v[left ? "inlet" : "outlet"];
    YAML::Node data(YAML::NodeType::Undefined);
    if (bc) data.reset(bc);
    const auto outletType=configValue(v,"outletType",std::string(),"vessel");
    if (!left && v["outletType"]) {
        require(!data,"choose outlet or outletType, not both");
        if (outletType=="wk3") {
            YAML::Node wk;
            wk["type"]="wk3";
            for (const char* key : {"R1","R2","Cc","Pout","PcInit"}) if (v[key]) wk[key]=v[key];
            data.reset(wk);
        } else if (outletType=="resistance") {
            require(v["R1"].IsDefined()!=v["R_TOT"].IsDefined(),"choose R_TOT or R1 for resistance");
            YAML::Node outlet;
            outlet["type"]="resistance";
            outlet["R"]=v[v["R1"] ? "R1" : "R_TOT"];
            outlet["value"]=configValue(v,"Pout",0.,"resistance");
            data.reset(outlet);
        } else if (outletType=="wall") data.reset(YAML::Node("wall"));
        else throw std::invalid_argument("network: unsupported outletType "+outletType);
    }
    if (!left) {
        if (outletType!="wk3") require(!v["R2"] && !v["Cc"] && !v["PcInit"],
                                      "top-level Windkessel parameters require outletType wk3");
        if (outletType!="resistance") require(!v["R_TOT"],"R_TOT requires outletType resistance");
        if (outletType!="wk3" && outletType!="resistance")
            require(!v["Pout"] && !v["R1"],"top-level R1/Pout require outletType");
    }
    if (left && v["inlet file"]) {
        const auto mode=data.as<std::string>();
        require(mode=="Q" || mode=="P","inlet file requires Q or P");
        const auto path=directory/v["inlet file"].as<std::string>();
        std::ifstream file(path);
        require(file.good(),"cannot read "+path.string());
        Signal wave;
        wave.bc.kind=mode=="Q" ? Kind::flow : Kind::pressure;
        std::string line;
        double peak=0.;
        while (std::getline(file,line)) {
            if (line.find_first_not_of(" \t\r")==std::string::npos) continue;
            std::istringstream row(line);
            double t,value;
            std::string extra;
            require((row>>t>>value) && !(row>>extra) && std::isfinite(t) && std::isfinite(value)
                    && (wave.knots.empty() || t>wave.knots.back()[0]),"invalid two-column waveform");
            peak=std::max(peak,std::abs(value));
            wave.knots.push_back({t,value});
            knots.insert(t);
        }
        require(wave.knots.size()>=2 && wave.knots.front()[0]==0. &&
                wave.knots.back()[0]==period &&
                std::abs(wave.knots.front()[1]-wave.knots.back()[1])<=1.e-10*peak,
                "file waveform must span a single continuous period");
        wave.knots.back()[1]=wave.knots.front()[1];
        port.terminal=std::move(wave);
    } else if (data && data.IsMap() && data["type"].as<std::string>("")=="wk3") {
        keys(data,{"type","R1","R2","Cc","Pout","PcInit"});
        Load load{finite(data["R1"]),finite(data["R2"]),finite(data["Cc"]),configValue(data,"Pout",0.,"wk3")};
        const double pc=configValue(data,"PcInit",p0,"wk3");
        require(load.r1>=0. && load.r2>0. && load.capacitance>0. && std::isfinite(pc)
                && std::isfinite(load.downstream),"invalid three-element Windkessel");
        port.load=loads.size();
        loads.push_back(load);
        fields.pc.push_back(pc);
    } else if (data) port.terminal=input::signal(data,period,knots);
    return port;
}

void Network::Impl::append(const std::array<YAML::Node,2>& v, const YAML::Node* pair) {
    const int lanes=pair ? 2 : 1;
    const auto x=input::faces(v[0]);
    Grid g(x,pair ? input::faces(v[1]) : x);
    const auto n=g.size();
    Segment all{std::move(g),std::vector<Material>(n),rho,{}};
    all.secondOrder=secondOrder;
    std::vector<Trace> initial(n);
    std::array<std::string,2> labels;
    std::array<Port,2> left{},right{};
    const auto type=pair ? configValue(*pair,"wall",std::string("sqrt"),"dissection") : "sqrt";
    require(type=="linear" || type=="sqrt","invalid free-wall law");
    const auto law=type=="sqrt" ? Wall::squareRoot : Wall::linear;
    for (int i=0; i<lanes; ++i) {
        labels[i]=v[i]["label"].as<std::string>();
        input::readLumen(v[i],i,mu,sigma,law,all,initial);
        left[i]=port(v[i],true,initial.front().p[i]);
        right[i]=port(v[i],false,initial.back().p[i]);
    }

    const auto kernels=input::wallKernels(v,n,lanes,unsteady);

    // A tap splits BOTH lanes at the same face. The continuing partner gets
    // a private degree-two hydraulic node unless another branch uses it too.
    std::map<std::size_t,std::array<Port,2>> cuts;
    if (pair) {
        input::readFlap(*pair,all);
        std::set<std::string> ids;
        for (const auto& opening : all.tears)
            require(opening.cell<n && !opening.id.empty() && ids.insert(opening.id).second,
                    "invalid or duplicated opening in "+labels[0]);
        if (const auto taps=(*pair)["taps"]) {
            require(taps.IsSequence(),"taps must be a list");
            std::set<int> used{left[0].node,left[1].node,right[0].node,right[1].node};
            for (const auto& tap : taps) {
                keys(tap,{"face","trueNode","falseNode"});
                const auto j=tap["face"].as<std::size_t>();
                require(j>0 && j<n && !cuts.contains(j) && (tap["trueNode"] || tap["falseNode"]),
                        "tap requires one distinct interior paired face and a node");
                std::array<Port,2> ports{};
                for (int i=0; i<2; ++i) {
                    const auto node=tap[i==0 ? "trueNode" : "falseNode"];
                    if (node) ports[i].node=node.as<int>();
                    else {
                        require(lastNode<std::numeric_limits<int>::max(),"no free partner node id");
                        ports[i].node=++lastNode;
                    }
                    require(ports[i].node>0 && used.insert(ports[i].node).second,
                            "tap needs distinct true/false node IDs");
                }
                cuts.emplace(j,ports);
            }
        }
    }
    cuts.emplace(n,right);
    std::size_t start=0;
    for (const auto& [end,ports] : cuts) {
        std::vector<double> nodes(x.begin()+start,x.begin()+end+1);
        Segment part{Grid(nodes,nodes),{all.material.begin()+start,all.material.begin()+end},rho,all.drag};
        part.secondOrder=secondOrder;
        part.totalHead=totalHead;
        if (!unsteady) for (int i=0; i<lanes; ++i) {
            const auto& drag=all.cellDrag[i];
            if (!drag.empty()) part.cellDrag[i].assign(drag.begin()+start,drag.begin()+end);
        }
        for (auto opening : all.tears) if (opening.cell>=start && opening.cell<end) {
            opening.cell-=start;
            part.tears.push_back(std::move(opening));
        }
        std::vector<State> cells;
        cells.reserve(end-start);
        for (auto j=start; j<end; ++j) {
            if (pair) cells.push_back(state(all.material[j],initial[j]));
            else cells.push_back({{shockfv::inverse(artery(all,j),initial[j].p[0]),0.},initial[j].q});
        }
        if (unsteady) {
            part.drag={};
            std::span<const womersley::WallSpectrum> field=kernels;
            if (!field.empty()) field=field.subspan(start*lanes,(end-start)*lanes);
            fields.friction.emplace_back(part,cells,mu,lanes,field);
        }
        blocks.push_back({std::move(part),labels,left,ports,start});
        fields.cells.push_back(std::move(cells));
        left=ports;
        start=end;
    }
}

Network::Impl::Impl(const YAML::Node& cfg, std::filesystem::path base) : directory(std::move(base)) {
    keys(cfg,{"solver","blood","network","dissection","project_name","outputDir","write_results"});
    if (const auto list=cfg["write_results"]) {
        require(list.IsSequence(),"write_results must be a list");
        for (const auto& item : list) {
            const auto key=item.as<std::string>();
            require(key=="A" || key=="P" || key=="Q" || key=="u","unsupported field "+key);
        }
    }
    const auto solver=cfg["solver"], blood=cfg["blood"], def=cfg["dissection"];
    keys(solver,{"scheme","Ccfl","Period","cycles","outputCycles","outputSamples","OUTPUTNSTEP","wall_friction","reconstruction","energy_audit","dt","nsteps","order"});
    keys(blood,{"rho","mu","sigma"});
    require(solver["scheme"].as<std::string>()=="dissection","network requires scheme dissection");
    rho=finite(blood["rho"]);
    mu=finite(blood["mu"]);
    sigma=configValue(blood,"sigma",.5,"blood");
    period=configValue(solver,"Period",1.,"solver");
    cycles=configValue(solver,"cycles",1,"solver");
    cfl=configValue(solver,"Ccfl",.4,"solver");
    writeEvery=configValue(solver,"OUTPUTNSTEP",1000,"solver");
    firstCycle=configValue(solver,"outputCycles",cycles-1,"solver");
    const int order=configValue(solver,"order",2,"solver");
    secondOrder=order==2;
    require(rho>0. && mu>=0. && std::abs(sigma)<1.,"invalid blood material");
    require(period>0. && cycles>0 && std::isfinite(period*cycles) && cfl>0. && cfl<=.5 &&
            firstCycle>=0 && firstCycle<cycles && writeEvery>0 && (order==1 || order==2),
            "invalid period, cycles, output settings, order or CFL (0 < Ccfl <= 0.5)");
    cap=input::stepCap(solver,period);
    samplesGrid=input::outputGrid(solver,period,cycles);
    unsteady=input::useZielke(solver,mu);
    totalHead=input::useTotalHead(solver);
    energyAudit=configValue(solver,"energy_audit",false,"solver");
    knots.insert(period);
    const auto network=cfg["network"];
    require(network.IsSequence() && network.size()>=2,"expected vessel list");
    std::map<std::string,YAML::Node> vessels;
    std::set<int> endpoints;
    for (const auto& v : network) {
        const auto label=v["label"].as<std::string>();
        input::validateLabel(label);
        require(vessels.emplace(label,vesselInput(v,sigma)).second,"duplicated vessel label "+label);
        const int sn=v["sn"].as<int>(),tn=v["tn"].as<int>();
        require(sn>0 && tn>0 && sn!=tn,"invalid or identical end nodes for "+label);
        endpoints.insert(sn);
        endpoints.insert(tn);
        lastNode=std::max({lastNode,sn,tn});
    }
    std::vector<YAML::Node> pairs;
    if (def["pairs"]) {
        keys(def,{"pairs","nodeTears","nodeBoundaries"});
        if (const auto list=def["nodeBoundaries"]) {
            require(list.IsSequence(),"nodeBoundaries must be a list");
            for (const auto& item : list) {
                auto data=input::signal(item,period,knots,true);
                const int node=item["node"].as<int>();
                require(node>0 && nodeBoundaries.emplace(node,std::move(data)).second,
                        "invalid or duplicate boundary on node "+std::to_string(node));
                endpoints.insert(node); // also permits a supply on an interior tap
                lastNode=std::max(lastNode,node);
            }
        }
        if (const auto links=def["nodeTears"]) {
            require(links.IsSequence(),"nodeTears must be a list");
            for (const auto& link : links) {
                keys(link,{"id","trueNode","falseNode","R","area","Cd","inertance","Qinit"});
                const int t=link["trueNode"].as<int>(), f=link["falseNode"].as<int>();
                require(t>0 && f>0 && t!=f,"invalid nodal tear endpoints");
                const auto hole=input::readTear(link,0,rho);
                const double inertia=configValue(link,"inertance",0.,"node tear");
                require(inertia>=0. && std::isfinite(inertia),"invalid nodal tear inertance");
                require(inertia>0. || !link["Qinit"],"Qinit on a node tear requires positive inertance");
                const double flow=configValue(link,"Qinit",0.,"node tear");
                require(std::isfinite(flow),"invalid initial tear flow");
                nodeTears.push_back({hole.id,t,f,hole.resistance,hole.quadratic,inertia});
                if (inertia>0. || !fields.openings.empty()) {
                    fields.openings.resize(nodeTears.size());
                    fields.openings.back().flow=flow;
                }
                endpoints.insert(t);
                endpoints.insert(f);
                lastNode=std::max({lastNode,t,f});
            }
        }
        require(def["pairs"].IsSequence() && def["pairs"].size(),"pairs must be a nonempty list");
        for (const auto& item : def["pairs"]) pairs.push_back(item);
    } else pairs.push_back(def);
    for (const auto& pair : pairs) {
        keys(pair,{"trueLumen","falseLumen","wall","kappa","flapCompliance","tears","taps"});
        const auto a=pair["trueLumen"].as<std::string>(), b=pair["falseLumen"].as<std::string>();
        require(a!=b && vessels.contains(a) && vessels.contains(b),"unknown or reused lumen label");
        if (const auto list=pair["taps"]) {
            require(list.IsSequence(),"taps must be a list");
            for (const auto& tap : list)
                for (const auto key : {"trueNode","falseNode"})
                    if (tap[key]) require(endpoints.contains(tap[key].as<int>()),"tap node has no branch endpoint");
        }
        append({vessels.at(a),vessels.at(b)},&pair);
        vessels.erase(a);
        vessels.erase(b);
    }
    for (const auto& [name,v] : vessels) append({v,YAML::Node()},nullptr);
    check(fields);
    stage(fields,0.); // reject inconsistent node or terminal data before opening output
}

void Network::Impl::check(const Fields& u) const {
    for (double p : u.pc) if (!std::isfinite(p)) throw std::domain_error("network: non-finite capacitor pressure");
    for (std::size_t k=0; k<blocks.size(); ++k) {
        const auto& block=blocks[k];
        for (std::size_t j=0; j<u.cells[k].size(); ++j) {
            const auto& v=u.cells[k][j];
            if (block.paired()) {
                speedBound(block.segment.material[j],interior(block,j,v),rho);
            } else {
                const auto m=artery(block.segment,j);
                if (!(v.a[0]>0. && std::isfinite(v.a[0]) && std::abs(v.q[0]/v.a[0])<m.c(v.a[0])))
                    throw std::domain_error("network: collapsed or non-subcritical artery "+block.names[0]);
            }
        }
    }
}

Pair Network::Impl::phaseAndNextKnot(double t) const {
    // Use the same absolute cycle boundaries as run(). Subtracting a
    // rounded cycle start can otherwise put a knot just ahead of itself.
    double cycle=std::floor(t/period);
    if ((cycle+1.)*period<=t) ++cycle;
    if (cycle*period>t) --cycle;
    const double base=cycle*period;
    double phase=t-base, next=samplesGrid.next(cycle,period,t);
    auto it=knots.lower_bound(phase);
    if (it!=knots.begin() && base+*std::prev(it)==t) phase=*std::prev(it);
    for (; it!=knots.end() && *it<period; ++it) {
        const double absolute=base+*it;
        if (absolute==t) phase=*it;
        if (absolute>t) {
            next=std::min(next,absolute);
            break;
        }
    }
    if (!(next>t)) throw std::runtime_error("network: waveform below clock resolution");
    return {phase,next};
}

Stage Network::Impl::boundaries(const Fields& u, double t, double dt) const {
    Stage s;
    s.faces.reserve(2*blocks.size());
    const double phase=phaseAndNextKnot(t)[0];
    for (std::size_t k=0; k<blocks.size(); ++k) {
        const auto& block=blocks[k];
        for (bool left : {true,false}) {
            const auto j=left ? 0 : block.segment.grid.size()-1;
            const auto& ports=left ? block.left : block.right;
            Face f{block.paired(),left,block.segment.material[j],interior(block,j,u.cells[k][j])};
            if (block.segment.totalHead)
                f.interior=detail::steadyEnd(block.segment,j,u.cells[k][j],f.interior,left,f.size(),
                                             unsteady ? &u.friction[k] : nullptr);
            for (int i=0; i<f.size(); ++i) f.ports[i]=ports[i].at(phase,u.pc,loads);
            s.faces.push_back(f);
        }
    }
    std::vector<NodeBoundary> supplies;
    supplies.reserve(nodeBoundaries.size());
    for (const auto& [node,signal] : nodeBoundaries)
        supplies.push_back({node,signal.at(phase)});
    s.junction=solveJunctions(s.faces,rho,nodeTears,supplies,{u.openings,dt});
    return s;
}

BranchSample Network::Impl::branch(const Stage& s, std::size_t index, int i) const {
    const auto& block=blocks[index/2];
    const auto& seg=block.segment;
    const auto& g=seg.grid;
    const auto& f=s.faces[index];
    const auto& port=f.ports[i];
    const auto& trace=s.junction.traces[index];
    const auto face=f.left ? 0 : g.size();
    const auto j=f.left ? 0 : g.size()-1;
    auto area=[&](Trace v) {
        return f.paired ? state(f.material,v).a[i] : shockfv::inverse(artery(seg,j),v.p[0]);
    };
    const double a=area(f.interior), w=f.sign()*trace.q[i];
    const double loss=port.resistance*w+.5*rho*port.loss*w*std::abs(w)/(a*a);
    const auto lane=f.paired ? (i==0 ? Lumen::trueLumen : Lumen::falseLumen) : Lumen::artery;
    return {block.names[i],block.names[1-i],lane,port.node,f.left,block.offset+face,g.face(face),
            area(trace),trace.q[i],trace.p[i],loss};
}

Stage Network::Impl::stage(const Fields& u, double t, double dt) const {
    auto s=boundaries(u,t,dt);
    s.dpc.resize(loads.size());
    s.distal.resize(loads.size());
    const auto& traces=s.junction.traces;
    for (std::size_t k=0; k<blocks.size(); ++k) {
        const auto& b=blocks[k];
        const auto& seg=b.segment;
        const auto l=traces[2*k], r=traces[2*k+1];
        const auto* wall=unsteady ? &u.friction[k] : nullptr;
        const std::array<Trace,2> solved{l,r};
        s.rates.push_back(b.paired() ? detail::spatialRates(seg,u.cells[k],{},&solved,wall)
                                     : ordinary(seg,u.cells[k],l,r,wall));
        s.limit=std::min(s.limit,s.rates.back().stepLimit);
        if (unsteady) s.limit=std::min(s.limit,u.friction[k].stepLimit(seg,u.cells[k],b.size()));
        for (int e=0; e<2; ++e) {
            const auto& ports=e==0 ? b.left : b.right;
            const auto& f=s.faces[2*k+e];
            const auto& v=traces[2*k+e];
            for (int i=0; i<b.size(); ++i) if (ports[i].load) {
                const auto j=*ports[i].load;
                const auto& load=loads[j];
                s.distal[j]=(u.pc[j]-load.downstream)/load.r2;
                s.dpc[j]=(-f.sign()*v.q[i]-s.distal[j])/load.capacitance;
                // Include both leakage and the acoustic response of the feeding port.
                const double response=b.paired() ? std::abs(incomingAdmittance(f.material,v,rho,f.left)[i][i])
                    : [&] {
                        const auto law=artery(seg,e==0 ? 0 : seg.grid.size()-1);
                        const double a=shockfv::inverse(law,v.p[0]), c=law.c(a);
                        return (a*c+std::abs(v.q[0]))/(rho*c*c);
                    }();
                s.limit=std::min(s.limit,load.capacitance/(1./load.r2+response/(1.+load.r1*response)));
            }
        }
    }
    if (!(s.limit>0.) || !std::isfinite(s.limit)) throw std::domain_error("network: invalid explicit step limit");
    return s;
}

double Network::Impl::volume(const Fields& u) const {
    long double sum=0.;
    for (std::size_t k=0; k<blocks.size(); ++k) {
        const auto v=dissection::volume(blocks[k].segment.grid,u.cells[k]);
        sum+=v[0]+v[1];
    }
    return static_cast<double>(sum);
}

void Network::Impl::accountStage(EnergyBudget& e, const Stage& s, const Fields& u, double w) const {
    for (std::size_t k=0; k<blocks.size(); ++k)
        detail::stageEnergy(e,blocks[k].segment,u.cells[k],s.rates[k],blocks[k].size(),w);
    for (const auto& c : s.junction.internal) {
        e.work+=w*c.head*c.injection;
        e.branch+=w*c.dissipation;
    }
    // Terminals (including WK3) lie outside this control volume. Use
    // kinetic head at the solved trace, not at the nearest cell center.
    for (std::size_t k=0; k<s.faces.size(); ++k) {
        const auto& face=s.faces[k];
        const auto& v=s.junction.traces[k];
        for (int i=0; i<face.size(); ++i) if (face.ports[i].terminal) {
            const auto& m=face.material;
            const double area=face.paired ? state(m,v).a[i]
                : shockfv::inverse({m.a0[0],m.beta[0],m.reference[0],rho},v.p[0]);
            const double speed=v.q[i]/area;
            e.work+=w*face.sign()*v.q[i]*(v.p[i]+.5*rho*speed*speed);
        }
    }
}

Network::Impl::Record Network::Impl::step(double maxDt) {
    require(maxDt>0. && std::isfinite(maxDt),"invalid step cap");
    const double target=phaseAndNextKnot(now)[1];
    Record rec;
    rec.initial=stage(fields,now);
    auto& a=rec.initial;
    double dt=std::min({maxDt,cap,target-now,cfl*a.limit});
    Fields trial=fields;
    auto update=[&](const Stage& second) {
        for (std::size_t k=0; k<blocks.size(); ++k) {
            for (std::size_t j=0; j<trial.cells[k].size(); ++j) {
                const auto& f=a.rates[k].rhs[j];
                const auto& g=second.rates[k].rhs[j];
                auto& v=trial.cells[k][j];
                const auto& initial=fields.cells[k][j];
                for (int i=0; i<blocks[k].size(); ++i) {
                    v.a[i]=initial.a[i]+.5*dt*(f.a[i]+g.a[i]);
                    v.q[i]=initial.q[i]+.5*dt*(f.q[i]+g.q[i]);
                }
            }
            // Recompute the integrated shear from the accepted history in
            // both stages. A retried step overwrites all trial histories.
            if (unsteady) fields.friction[k].apply(blocks[k].segment,fields.cells[k],
                                                    trial.cells[k],dt,trial.friction[k]);
        }
        for (std::size_t j=0; j<loads.size(); ++j)
            trial.pc[j]=fields.pc[j]+.5*dt*(a.dpc[j]+second.dpc[j]);
        // The predictor takes the start flow and freshly evaluated head.
        // The corrector takes the trapezoidal flow from the coupled solve.
        if (!fields.openings.empty()) trial.openings=second.junction.openings;
        check(trial);
    };
    for (int retry=0; retry<30 && now+dt>now; ++retry) {
        if (dt!=target-now) dt=detail::clockStep(now,dt);
        try {
            update(a);
            const double end=dt==target-now ? target : now+dt;
            rec.predicted=stage(trial,end,dt);
            const auto& b=rec.predicted;
            if (dt>(1.+16.*std::numeric_limits<double>::epsilon())*cfl*b.limit) {
                dt=.99*cfl*b.limit;
                continue;
            }
            auto& audit=rec.stats;
            if (energyAudit) {
                auto& e=audit.energy.emplace();
                accountStage(e,a,fields,.5*dt);
                accountStage(e,b,trial,.5*dt);
                for (std::size_t j=0; j<nodeTears.size(); ++j) {
                    const auto z=openingEnergy(nodeTears[j],a.junction.openings[j],b.junction.openings[j],dt);
                    e.opening+=z.change;
                    e.nodeHydraulic+=z.loss;
                    e.openingQuadrature+=z.quadrature;
                }
            }
            update(b);
            if (audit.energy) {
                auto& e=*audit.energy;
                for (std::size_t k=0; k<blocks.size(); ++k) {
                    const auto& seg=blocks[k].segment;
                    detail::storageEnergy(e,seg,fields.cells[k],trial.cells[k],blocks[k].size());
                    if (unsteady) fields.friction[k].addEnergy(e,seg,fields.cells[k],trial.cells[k],
                                                             dt,trial.friction[k]);
                }
                detail::validateEnergy(e);
            }
            audit.dt=dt;
            for (const Stage* stageData : {static_cast<const Stage*>(&a),&b}) {
                for (const auto& c : stageData->junction.internal) {
                    audit.maxImbalance=std::max(audit.maxImbalance,std::abs(c.imbalance));
                    audit.maxHeadError=std::max(audit.maxHeadError,c.headError);
                    audit.maxPowerError=std::max(audit.maxPowerError,
                        std::abs(c.power+c.dissipation+c.head*(c.transfer-c.injection)));
                    audit.externalVolume+=.5*dt*c.injection;
                }
                for (std::size_t k=0; k<stageData->faces.size(); ++k) {
                    const auto& face=stageData->faces[k];
                    for (int i=0; i<face.size(); ++i)
                        if (face.ports[i].terminal)
                            audit.externalVolume+=.5*dt*face.sign()*stageData->junction.traces[k].q[i];
                }
            }
            audit.volumeDefect=volume(trial)-volume(fields)-audit.externalVolume;
            // This is the only commit point, including RCR and both lumen lanes.
            fields=std::move(trial);
            now=end;
            ++steps;
            return rec;
        } catch (const std::domain_error&) {
            if (retry==29) throw;
            dt*=.5;
        }
    }
    throw std::runtime_error("network: admissible step below clock resolution");
}

Network::Network(const YAML::Node& cfg, const std::filesystem::path& inputDirectory) :
    impl(std::make_unique<Impl>(cfg,inputDirectory)) {}
Network::Network(Network&&) noexcept=default;
Network& Network::operator=(Network&&) noexcept=default;
Network::~Network()=default;

double Network::time() const { return impl->now; }
double Network::bloodVolume() const { return impl->volume(impl->fields); }
NetworkStep Network::advance(double cap) { return impl->step(cap).stats; }

std::vector<NetworkSample> Network::samples() const { return impl->samples(); }
JunctionSnapshot Network::junctions() const {
    auto s=impl->boundaries(impl->fields,impl->now);
    JunctionSnapshot result{impl->now,{},std::move(s.junction.internal),std::move(s.junction.openings)};
    for (std::size_t k=0; k<s.faces.size(); ++k)
        for (int i=0; i<s.faces[k].size(); ++i) result.ports.push_back(impl->branch(s,k,i));
    return result;
}

std::vector<NetworkSample> Network::Impl::samples() const {
    std::vector<NetworkSample> result;
    for (std::size_t k=0; k<blocks.size(); ++k) {
        const auto& block=blocks[k];
        for (std::size_t j=0; j<block.segment.grid.size(); ++j) {
            const auto& u=fields.cells[k][j];
            const auto v=interior(block,j,u);
            const double shift=block.paired() ? block.segment.material[j].compliance*(v.p[0]-v.p[1]) : 0.;
            for (int i=0; i<block.size(); ++i)
                result.push_back({block.names[i],block.names[1-i],j+block.offset,block.segment.grid.center(j),
                                  u.a[i],u.q[i],v.p[i],i==0 ? shift : -shift,
                                  unsteady ? std::optional{fields.friction[k].wallShear(j,i,u)} : std::nullopt});
        }
    }
    return result;
}

void Network::Impl::write(const std::filesystem::path& output) {
    require(steps==0,"run requires a fresh network");
    require(!output.empty(),"empty output directory");
    std::filesystem::create_directories(output);
    for (auto file : {"fields.csv","balance.csv","nodes.csv","ports.csv","branches.csv","tears.csv",
                      "node_tears.csv","node_tear_energy.csv","node_boundaries.csv","loads.csv","energy.csv"})
        require(!std::filesystem::exists(output/file),"output exists, select a new outputDir");
    auto csv=[&](const char* name, const std::string& header) {
        std::ofstream file;
        file.exceptions(std::ios::failbit|std::ios::badbit);
        file.open(output/name);
        file << std::setprecision(17) << header << '\n';
        return file;
    };
    std::string header="step,time_s,vessel,partner,cell,x_m,A_m2,Q_m3_s,p_Pa,flap_gain_m2,u_m_s";
    if (unsteady) header+=",WSS_Pa";
    auto profiles=csv("fields.csv",header);
    auto balance=csv("balance.csv","step,time_s,dt_s,blood_m3,port_in_m3,capacitor_delta_m3,system_in_m3,"
                     "blood_defect_m3,system_defect_m3,max_lumen_defect_m3,max_node_defect_m3_s,"
                     "max_head_defect_Pa,max_power_defect_W");
    auto nodes=csv("nodes.csv","step,stage,time_s,node,degree,head_Pa,net_m3_s,max_head_defect_Pa,"
                   "power_W,loss_W,iterations,to_tears_m3_s");
    std::ofstream energy;
    if (energyAudit) energy=csv("energy.csv",detail::energyHeader);
    std::ofstream supplies;
    if (!nodeBoundaries.empty())
        supplies=csv("node_boundaries.csv","step,stage,time_s,cycle,node,head_Pa,injection_m3_s,"
                     "volume_in_m3,power_in_W");
    auto ports=csv("ports.csv","step,stage,time_s,node,vessel,partner,lumen,end,face,x_m,"
                   "A_m2,p_Pa,Q_m3_s,from_node_m3_s,interior_p_Pa,interior_Q_m3_s,"
                   "head_loss_Pa,volume_from_node_m3");
    auto branches=csv("branches.csv","cycle,time_s,node,vessel,partner,lumen,end,face,x_m,"
                      "forward_m3,reverse_m3,net_from_node_m3,mean_Q_m3_s,min_Q_m3_s,max_Q_m3_s,mean_p_Pa");
    auto tears=csv("tears.csv","step,time_s,TL,FL,id,cell,x_m,delta_p_Pa,Q_TF_m3_s,"
                   "step_TF_m3,forward_m3,reverse_m3");
    auto links=csv("node_tears.csv","step,stage,time_s,cycle,id,true_node,false_node,delta_head_Pa,"
                   "Q_TF_m3_s,loss_W,volume_TF_m3,forward_m3,reverse_m3");
    std::ofstream openingWork;
    if (!fields.openings.empty())
        openingWork=csv("node_tear_energy.csv","step,time_s,cycle,id,Q0_m3_s,Q1_m3_s,energy_J,"
                          "delta_energy_J,work_J,loss_J,defect_J");
    auto capacitors=csv("loads.csv","step,time_s,node,vessel,Pc_Pa,from_vessel_m3,distal_m3,defect_m3");
    auto snapshot=[&] {
        for (const auto& v : samples()) {
            profiles << steps << ',' << now << ',' << v.label << ',' << v.partner << ',' << v.cell
                     << ',' << v.x << ',' << v.area << ',' << v.flow << ',' << v.pressure
                     << ',' << v.flapArea << ',' << v.flow/v.area;
            if (v.wallShear) profiles << ',' << *v.wallShear;
            profiles << '\n';
        }
    };
    const auto initialPc=fields.pc;
    const double startVolume=volume(fields);
    std::vector<Pair> start,net(blocks.size());
    std::vector<std::vector<Pair>> exchanges;
    std::vector<Pair> nodeExchanges(nodeTears.size());
    for (std::size_t k=0; k<blocks.size(); ++k) {
        start.push_back(dissection::volume(blocks[k].segment.grid,fields.cells[k]));
        exchanges.emplace_back(blocks[k].segment.tears.size());
    }
    double external=0.,systemIn=0.,peak=0.,maxFlow=0.,maxHead=0.;
    snapshot();
    for (int cycle=0; cycle<cycles; ++cycle) {
        const double finalTime=(cycle+1)*period;
        std::vector<std::array<CycleFlow,2>> flows(2*blocks.size());
        while (now<finalTime) {
            const auto oldPc=fields.pc;
            const double previous=now;
            const auto rec=step(finalTime-now);
            const auto& report=rec.stats;
            const auto& a=rec.initial;
            const auto& b=rec.predicted;
            const double dt=report.dt;
            if (report.energy) detail::writeEnergy(energy,steps,now,dt,*report.energy);
            const bool atOutput=samplesGrid.count ? now==samplesGrid.next(cycle,period,previous)
                                                  : steps%writeEvery==0 || now==finalTime;
            const bool publish=cycle>=firstCycle && atOutput;
            double system=report.externalVolume;
            double largest=0.;
            if (!nodeBoundaries.empty()) {
                for (int i=0; i<2; ++i) {
                    const auto& s=i==0 ? a : b;
                    for (const auto& c : s.junction.internal) if (nodeBoundaries.contains(c.node))
                        supplies << steps << ',' << i << ',' << (i==0 ? previous : now) << ',' << cycle+1
                                 << ',' << c.node << ',' << c.head << ',' << c.injection << ','
                                 << .5*dt*c.injection << ',' << c.head*c.injection << '\n';
                }
            }
            // A junction tear is already accounted for by the solved vessel
            // fluxes. There is no second source in either adjoining cell.
            for (std::size_t j=0; j<nodeTears.size(); ++j) {
                const auto& hole=nodeTears[j];
                auto& parts=nodeExchanges[j];
                if (hole.inertance>0.) {
                    const auto startFlow=a.junction.openings[j], endFlow=b.junction.openings[j];
                    const auto z=openingEnergy(hole,startFlow,endFlow,dt);
                    const double q0=startFlow.flow, q1=endFlow.flow;
                    openingWork << steps << ',' << now << ',' << cycle+1 << ',' << hole.id
                                << ',' << q0 << ',' << q1 << ',' << .5*hole.inertance*q1*q1
                                << ',' << z.change << ',' << z.work << ',' << z.loss
                                << ',' << z.change+z.loss-z.work << '\n';
                }
                for (int stage=0; stage<2; ++stage) {
                    const auto v=(stage==0 ? a : b).junction.openings[j];
                    const double volume=.5*dt*v.flow;
                    parts[0]+=std::max(0.,volume);
                    parts[1]+=std::max(0.,-volume);
                    links << steps << ',' << stage << ',' << (stage==0 ? previous : now) << ',' << cycle+1 << ','
                          << hole.id << ',' << hole.trueNode << ',' << hole.falseNode << ','
                          << v.deltaHead << ',' << v.flow << ','
                          << (hole.inertance>0. ? hole.loss(v.flow) : v.deltaHead)*v.flow << ','
                          << volume << ',' << parts[0] << ',' << parts[1] << '\n';
                }
            }
            for (std::size_t k=0; k<blocks.size(); ++k) {
                const auto& block=blocks[k];
                const auto& seg=block.segment;
                const auto& g=seg.grid;
                const auto v=dissection::volume(g,fields.cells[k]);
                double volumeTF=0.;
                for (std::size_t h=0; h<seg.tears.size(); ++h) {
                    const auto& tear=seg.tears[h];
                    const auto j=tear.cell;
                    auto& parts=exchanges[k][h];
                    const double va=.5*dt*a.rates[k].transfer[h], vb=.5*dt*b.rates[k].transfer[h];
                    volumeTF+=va+vb;
                    parts[0]+=std::max(0.,va)+std::max(0.,vb);
                    parts[1]+=std::max(0.,-va)+std::max(0.,-vb);
                    const auto p=interior(block,j,fields.cells[k][j]).p;
                    tears << steps << ',' << now << ',' << block.names[0] << ',' << block.names[1] << ','
                          << tear.id << ',' << block.offset+j << ',' << g.center(j) << ',' << p[0]-p[1]
                          << ',' << tear.flow(p[0]-p[1]) << ',' << va+vb << ',' << parts[0] << ',' << parts[1] << '\n';
                }
                for (int i=0; i<block.size(); ++i) {
                    net[k][i]+=i==0 ? -volumeTF : volumeTF;
                    for (int e=0; e<2; ++e) {
                        const auto& port=e==0 ? block.left[i] : block.right[i];
                        const auto index=2*k+e;
                        auto& cycleFlow=flows[index][i];
                        const auto& qa=a.junction.traces[index];
                        const auto& qb=b.junction.traces[index];
                        cycleFlow.add(qa.q[i],qa.p[i],.5*dt);
                        cycleFlow.add(qb.q[i],qb.p[i],.5*dt);
                        const double from=.5*dt*a.faces[index].sign()*(a.junction.traces[index].q[i]
                                                                     +b.junction.traces[index].q[i]);
                        net[k][i]+=from;
                        if (port.load) {
                            const auto j=*port.load;
                            const double distal=.5*dt*(a.distal[j]+b.distal[j]);
                            system-=from+distal;
                            capacitors << steps << ',' << now << ',' << port.node << ',' << block.names[i]
                                       << ',' << fields.pc[j] << ',' << -from << ',' << distal << ','
                                       << loads[j].capacitance*(fields.pc[j]-oldPc[j])+from+distal << '\n';
                        }
                        const std::size_t face=e==0 ? 0 : g.size();
                        const auto* lane=block.paired() ? (i==0 ? "TL" : "FL") : "artery";
                        if (now==finalTime) {
                            const long double netQ=cycleFlow.forward-cycleFlow.reverse;
                            branches << cycle+1 << ',' << now << ',' << port.node << ',' << block.names[i]
                                     << ',' << block.names[1-i] << ',' << lane << ',' << (e==0 ? "sn" : "tn")
                                     << ',' << block.offset+face << ',' << g.face(face)
                                     << ',' << cycleFlow.forward << ',' << cycleFlow.reverse
                                     << ',' << a.faces[index].sign()*netQ << ',' << netQ/period
                                     << ',' << cycleFlow.minimum << ',' << cycleFlow.maximum
                                     << ',' << cycleFlow.pressure/period << '\n';
                        }
                        if (!publish) continue;
                        for (int stageIndex=0; stageIndex<2; ++stageIndex) {
                            const auto& s=stageIndex==0 ? a : b;
                            const auto& f=s.faces[index];
                            const auto v=branch(s,index,i);
                            const double flow=v.fromNode();
                            ports << steps << ',' << stageIndex << ',' << (stageIndex==0 ? previous : now)
                                  << ',' << port.node << ',' << block.names[i] << ',' << block.names[1-i]
                                  << ',' << lane
                                  << ',' << (e==0 ? "sn" : "tn") << ',' << block.offset+face << ',' << g.face(face)
                                  << ',' << v.area << ',' << v.pressure << ',' << v.flow << ',' << flow
                                  << ',' << f.interior.p[i] << ',' << f.interior.q[i] << ',' << v.headLoss
                                  << ',' << .5*dt*flow << '\n';
                        }
                    }
                    largest=std::max(largest,std::abs(v[i]-start[k][i]-net[k][i]));
                }
            }
            if (publish) {
                snapshot();
                for (int i=0; i<2; ++i) {
                    const auto& s=i==0 ? a : b;
                    for (const auto& c : s.junction.internal)
                        nodes << steps << ',' << i << ',' << (i==0 ? previous : now) << ',' << c.node << ','
                              << c.degree << ',' << c.head << ',' << c.imbalance << ',' << c.headError << ','
                              << c.power << ',' << c.dissipation << ',' << s.junction.iterations
                              << ',' << c.transfer << '\n';
                }
            }
            external+=report.externalVolume;
            systemIn+=system;
            double stored=0.;
            for (std::size_t j=0; j<loads.size(); ++j)
                stored+=loads[j].capacitance*(fields.pc[j]-initialPc[j]);
            const double v=volume(fields), defect=v-startVolume+stored-systemIn;
            balance << steps << ',' << now << ',' << dt << ',' << v << ',' << report.externalVolume << ','
                    << stored << ',' << system << ',' << v-startVolume-external << ',' << defect << ','
                    << largest << ',' << report.maxImbalance << ',' << report.maxHeadError << ','
                    << report.maxPowerError << '\n';
            peak=std::max(peak,std::abs(defect));
            maxFlow=std::max(maxFlow,report.maxImbalance);
            maxHead=std::max(maxHead,report.maxHeadError);
        }
    }
    if (supplies.is_open()) supplies.close();
    if (openingWork.is_open()) openingWork.close();
    if (energy.is_open()) energy.close();
    for (auto* file : {&profiles,&balance,&nodes,&ports,&branches,&tears,&links,&capacitors}) file->close();
    std::cout << "dissection network steps=" << steps << " blocks=" << blocks.size()
              << " max_system_defect_m3=" << peak << " max_node_defect_m3_s=" << maxFlow
              << " max_head_defect_Pa=" << maxHead << '\n';
}

void Network::run(const std::filesystem::path& path) { impl->write(path); }
} // namespace eon::cardio1d::dissection
