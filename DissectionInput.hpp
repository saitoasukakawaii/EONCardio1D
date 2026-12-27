#pragma once
// Shared SI inputs for isolated dissection segments and branched networks.
#include "eoncardio1d/Dissection.hpp"
#include "eoncardio1d/WomersleyMomentum.hpp"
#include "ConfigValue.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace eon::cardio1d::dissection::input {
inline void require(bool ok, const std::string& message) {
    if (!ok) throw std::invalid_argument("dissection: "+message);
}

inline void keys(const YAML::Node& node, std::initializer_list<std::string_view> allowed) {
    require(node.IsMap(),"expected a mapping");
    std::set<std::string> seen;
    for (const auto& item : node) {
        const auto key = item.first.as<std::string>();
        require(std::find(allowed.begin(),allowed.end(),key) != allowed.end(),"unsupported key "+key);
        require(seen.insert(key).second,"duplicate key "+key);
    }
}

inline double finite(const YAML::Node& node) {
    const double x = node.as<double>();
    require(std::isfinite(x),"expected a finite number");
    return x;
}

inline double stepCap(const YAML::Node& solver, double period) {
    require(!(solver["dt"] && solver["nsteps"]),"choose dt or nsteps");
    const int count=configValue(solver,"nsteps",1,"solver");
    require(count>0,"nsteps must be positive");
    const double cap=configValue(solver,"dt",period/count,"solver");
    require(cap>0. && std::isfinite(cap),"invalid dt or nsteps");
    return cap;
}

// Uniform, right-closed output times. Query absolute times instead of
// accumulating a sampling increment or storing an O(count) set of knots.
struct OutputGrid {
    int count=0;
    double next(double cycle, double period, double t) const {
        const double end=(cycle+1.)*period;
        if (!count) return end;
        auto time=[&](int j) {
            return j==count ? end : cycle*period+period*(double(j)/count);
        };
        int lo=1, hi=count;
        while (lo<hi) {
            const int mid=lo+(hi-lo)/2;
            if (time(mid)<=t) lo=mid+1;
            else hi=mid;
        }
        return time(lo);
    }
};

inline OutputGrid outputGrid(const YAML::Node& solver, double period, int cycles) {
    if (!solver["outputSamples"]) return {};
    require(!solver["OUTPUTNSTEP"],"choose outputSamples or OUTPUTNSTEP");
    const int n=solver["outputSamples"].as<int>();
    require(n>0,"outputSamples must be positive");
    const double last=period*cycles;
    require(period/n>=last-std::nextafter(last,0.),"outputSamples below clock resolution");
    return {n};
}

inline bool useTotalHead(const YAML::Node& solver) {
    const auto value=configValue(solver,"reconstruction",std::string("pressure"),"solver");
    require(value=="pressure" || value=="total_head",
            "dissection reconstruction must be pressure or total_head");
    return value=="total_head";
}

inline womersley::WallSpectrum wallKernel(const YAML::Node& node) {
    keys(node,{"resistance_ratio","perimeter_ratio","modes"});
    const auto modes=node["modes"];
    require(modes && modes.IsSequence() && modes.size()>0 && modes.size()<=womersley::poles.size(),
            "wall_kernel needs 1 to 34 modes");
    std::vector<womersley::Node> terms;
    for (const auto& term : modes) {
        require(term.IsSequence() && term.size()==2,"expected [rate, gain] in wall_kernel");
        terms.push_back({finite(term[0]),finite(term[1])});
    }
    return {finite(node["resistance_ratio"]),finite(node["perimeter_ratio"]),terms};
}

inline std::vector<womersley::WallSpectrum> wallKernels(const std::array<YAML::Node,2>& tubes,
                                                        std::size_t n, int lanes, bool unsteady) {
    std::vector<womersley::WallSpectrum> field;
    for (int i=0; i<lanes; ++i) {
        const auto spec=tubes[i]["wall_kernel"];
        if (!spec) continue;
        require(unsteady,"wall_kernel requires wall_friction: zielke");
        require(!tubes[i]["gamma_profile"],"wall_kernel already specifies the steady resistance");
        if (field.empty()) field.resize(n*lanes); // other lane defaults to a circle
        if (spec.IsSequence()) {
            require(spec.size()==n,"expected M wall_kernel entries");
            for (std::size_t j=0; j<n; ++j) field[j*lanes+i]=wallKernel(spec[j]);
        } else {
            const auto kernel=wallKernel(spec);
            for (std::size_t j=0; j<n; ++j) field[j*lanes+i]=kernel;
        }
    }
    return field;
}

inline bool useZielke(const YAML::Node& solver, double mu) {
    const auto value=configValue(solver,"wall_friction",std::string("quasi_steady"),"solver");
    require(value=="quasi_steady" || value=="zielke",
            "dissection wall_friction must be quasi_steady or zielke");
    require(value!="zielke" || mu>0.,"Zielke friction requires positive viscosity");
    return value=="zielke";
}

inline void validateLabel(const std::string& s) {
    require(!s.empty() && s.find_first_of("/\\,\"\r\n")==std::string::npos &&
            s.find('\0')==std::string::npos,"invalid network vessel label");
}

inline std::vector<double> field(const YAML::Node& node, std::size_t cells) {
    if (node.IsScalar()) return std::vector<double>(cells,finite(node));
    require(node.IsSequence() && node.size()==cells,"expected one value per paired cell");
    std::vector<double> f;
    f.reserve(cells);
    for (const auto& item : node) f.push_back(finite(item));
    return f;
}

inline std::vector<double> faces(const YAML::Node& v) {
    if (const auto nodes = v["xLists"]) {
        require(nodes.IsSequence() && nodes.size()>=2,"xLists must contain all axial faces");
        const auto n = nodes.size()-1;
        auto x = field(nodes,n+1);
        const double length = x.back()-x.front();
        require(!v["M"] || v["M"].as<std::size_t>()==n,"M conflicts with xLists");
        require(!v["L"] || std::abs(finite(v["L"])-length)<=
                16.*std::numeric_limits<double>::epsilon()*std::abs(length),"L conflicts with xLists");
        return x;
    }
    const int count = v["M"].as<int>();
    const double length = finite(v["L"]);
    require(count>0 && length>0.,"positive M and L required");
    const auto n = static_cast<std::size_t>(count);
    std::vector<double> x(n+1);
    for (std::size_t j=0; j<n; ++j) x[j] = (length/n)*j;
    x[n] = length;
    return x;
}

inline std::vector<double> faceMeans(const YAML::Node& values, std::size_t n) {
    require(values.IsSequence() && values.size()==n+1,"expected M+1 radius or thickness values");
    auto f = field(values,n+1);
    for (double v : f) require(v>0.,"nonpositive radius or thickness at a paired face");
    for (std::size_t j=0; j<n; ++j) f[j] = .5*(f[j]+f[j+1]);
    f.pop_back();
    return f;
}

struct Signal {
    Boundary bc;
    std::vector<Pair> knots;
    Boundary at(double t) const {
        auto b = bc;
        if (knots.empty()) return b;
        auto it = std::upper_bound(knots.begin(),knots.end(),t,
                                   [](double time, const Pair& sample) { return time<sample[0]; });
        if (it==knots.end()) b.value = knots.back()[1];
        else if (it==knots.begin()) b.value = knots.front()[1];
        else {
            const auto& a = *(it-1);
            b.value = std::lerp(a[1],(*it)[1],(t-a[0])/((*it)[0]-a[0]));
        }
        return b;
    }
};

inline Signal signal(const YAML::Node& node, double period, std::set<double>& phases,
                     bool atNode=false) {
    Signal s;
    if (!atNode && node.IsScalar() && node.as<std::string>()=="wall") return s;
    if (atNode) keys(node,{"node","type","value","R"});
    else keys(node,{"type","value","R"});
    const auto kind = node["type"].as<std::string>();
    if (kind=="flow") s.bc.kind = Kind::flow;
    else if (kind=="pressure") s.bc.kind = Kind::pressure;
    else if (kind=="resistance") {
        s.bc.kind = Kind::resistance;
        s.bc.resistance = finite(node["R"]);
        require(s.bc.resistance>0.,"positive resistance required");
    } else throw std::invalid_argument("expected wall, flow, pressure or resistance");
    require(!node["R"] || kind=="resistance","R on non-resistive boundary");
    const auto value = node["value"];
    if (value.IsScalar()) {
        s.bc.value = finite(value);
        return s;
    }
    require(value.IsSequence() && value.size()>=2,"expected scalar or [time, value] samples");
    for (const auto& sample : value) {
        require(sample.IsSequence() && sample.size()==2,"expected [time, value]");
        const double t = finite(sample[0]);
        require(s.knots.empty() || t>s.knots.back()[0],"non-increasing waveform time");
        phases.insert(t);
        s.knots.push_back({t,finite(sample[1])});
    }
    require(s.knots.front()[0]==0. && s.knots.back()[0]==period &&
            s.knots.front()[1]==s.knots.back()[1],"waveform must span one continuous period");
    return s;
}

inline void readLumen(const YAML::Node& x, int i, double mu, double sigma,
               Wall law, Segment& seg, std::vector<Trace>& initial) {
    const auto n=seg.grid.size();
    const double rho=seg.rho;
    const auto drag=[&](double gamma) {
        require(std::isfinite(gamma) && gamma>0.,"invalid gamma_profile");
        const double d=2.*std::numbers::pi*(gamma+2.)*mu/rho;
        require(std::isfinite(d),"non-finite wall friction");
        return d;
    };
    if (x["gamma_profile"] && x["gamma_profile"].IsSequence()) {
        seg.cellDrag[i]=field(x["gamma_profile"],n);
        for (double& value : seg.cellDrag[i]) value=drag(value);
        seg.drag[i]=0.;
    } else seg.drag[i]=drag(configValue(x,"gamma_profile",9.,"vessel"));
    const bool radius = x["R0"] || x["RLists"];
    const bool direct = x["beta"].IsDefined();
    require(radius!=x["A0"].IsDefined() && !(x["R0"] && x["RLists"]),
            "choose exactly one of R0, RLists and A0");
    require(!(x["RLists"] || x["hLists"]) || x["xLists"],"face data require xLists");
    const int thickness = x["h0"].IsDefined()+x["hR"].IsDefined()+x["hLists"].IsDefined();
    require(direct ? (!x["E"] && !thickness) : (x["E"] && thickness==1),
            "use beta or E with exactly one of h0, hR or hLists");
    const auto geo = x["RLists"] ? faceMeans(x["RLists"],n) : field(x[radius ? "R0" : "A0"],n);
    const auto elastic = field(x[direct ? "beta" : "E"],n);
    const auto h = direct ? std::vector<double>{} :
        (x["hLists"] ? faceMeans(x["hLists"],n) : field(x[x["h0"] ? "h0" : "hR"],n));
    auto optional = [&](const char* key) {
        return x[key] ? field(x[key],n) : std::vector<double>(n,0.);
    };
    const auto pd = optional("Pd"), ext = optional("Pext");
    const auto p = optional("Pinit"), q = optional("Qinit");
    for (std::size_t j=0; j<n; ++j) {
        auto& m = seg.material[j];
        require(geo[j]>0. && elastic[j]>0. && (direct || h[j]>0.),"invalid lumen material");
        m.wall = law;
        m.a0[i] = radius ? std::numbers::pi*geo[j]*geo[j] : geo[j];
        const double r = radius ? geo[j] : std::sqrt(geo[j]/std::numbers::pi);
        m.beta[i] = direct ? elastic[j] : elastic[j]*h[j]/((1.-sigma*sigma)*(x["hR"] ? 1. : r));
        m.reference[i] = pd[j]+ext[j];
        initial[j].p[i] = x["Pinit"] ? p[j] : m.reference[i];
        initial[j].q[i] = q[j];
    }
}

inline Tear readTear(const YAML::Node& tear, std::size_t cell, double rho) {
    Tear opening{tear["id"].as<std::string>(),cell,finite(tear["R"])};
    require(!opening.id.empty() && opening.id.find_first_not_of(
            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==std::string::npos,
            "invalid tear label");
    if (tear["area"]) {
        const double area=finite(tear["area"]), cd=configValue(tear,"Cd",1.,"tear");
        require(area>0. && cd>0. && cd<=1.,"positive area and 0 < Cd <= 1 required");
        const double effective=cd*area;
        opening.quadratic=.5*rho/(effective*effective);
    } else require(!tear["Cd"],"Cd requires tear area");
    opening.flow(0.);
    return opening;
}

inline void readFlap(const YAML::Node& def, Segment& seg) {
    const auto n=seg.grid.size();
    const double rho=seg.rho;
    require(def["flapCompliance"].IsDefined()!=def["kappa"].IsDefined(),
            "choose exactly one of flapCompliance and kappa");
    if (def["flapCompliance"]) {
        const auto c = field(def["flapCompliance"],n);
        for (std::size_t j=0; j<n; ++j) seg.material[j].compliance = c[j];
    } else {
        const auto k = def["kappa"];
        require(k.IsSequence() && k.size()==2,"expected [kappa_T,kappa_F]");
        const Pair weights{finite(k[0]),finite(k[1])};
        for (auto& m : seg.material) m.compliance = septalCompliance(m.a0,m.beta,weights);
    }
    if (const auto list = def["tears"]) {
        require(list.IsSequence(),"tears must be a list");
        for (const auto& tear : list) {
            keys(tear,{"id","cell","R","area","Cd"});
            seg.tears.push_back(readTear(tear,tear["cell"].as<std::size_t>(),rho));
        }
    }
}
} // namespace eon::cardio1d::dissection::input
