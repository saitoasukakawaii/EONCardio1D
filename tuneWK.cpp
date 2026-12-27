// Xiao, Alastruey & Figueroa (2014), Sec. 2.5.
// SI units throughout. Build this translation unit without -ffast-math.
#include "tuneWK.h"
#include "VesselPlan.h"
#include "ConfigValue.h"
#include "eoncardio1d/TerminalPeriod.hpp"
#include "eoncardio1d/FlowShare.hpp"
#include <optional>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void requireWK(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}
bool positive(double x) { return std::isfinite(x) && x > 0.0; }

struct Inflow { double mean, amplitude, deltaT; };
Inflow flowStats(const NetNode& inlet, const YAML::Node& opt, double period) {
    requireWK(inlet.profileData.size() >= 2, "Missing inlet profile");
    const auto& t = inlet.profileData[0];
    const auto& q = inlet.profileData[1];
    requireWK(t.size() >= 2 && t.size() == q.size() && t.front() == 0.0 &&
              t.back() <= period + 1.e-12*period, "Inlet samples must span one period starting at zero");
    double integral = 0.0;
    for (size_t i = 0; i < t.size(); ++i) {
        requireWK(std::isfinite(t[i]) && std::isfinite(q[i]), "Non-finite inflow");
        if (i) {
            requireWK(t[i] > t[i-1], "Inlet times must increase");
            integral += 0.5*(q[i] + q[i-1])*(t[i] - t[i-1]);
        }
    }
    // Same linear wrap as NetNode::getInterpolateValue for [0,T) profiles.
    if (t.back() < period) integral += 0.5*(q.back()+q.front())*(period-t.back());
    const auto lo = std::min_element(q.begin(), q.end());
    const auto hi = std::max_element(q.begin(), q.end());
    requireWK(positive(integral/period) && positive(*hi-*lo), "Check mean flow and pulse amplitude");
    const auto end = q.end() - (t.back() == period && q.front() == q.back() ? 1 : 0);
    const bool unique = std::count(q.begin(), end, *lo) == 1 && std::count(q.begin(), end, *hi) == 1;
    const double measured = std::abs(t[hi-q.begin()] - t[lo-q.begin()]);
    requireWK(unique || opt["deltaT"], "Ambiguous inflow extrema. Set tuneWindKessel.deltaT in seconds");
    const double gap = opt["deltaT"] ? opt["deltaT"].as<double>() : measured;
    if (unique && std::abs(gap-measured) > 1.e-8*period)
        std::cerr << "tuneWK warning: using configured deltaT=" << gap
                  << " s, waveform gives " << measured << " s\n";
    requireWK(positive(gap) && gap < period, "Require 0 < deltaT < Period");
    return {integral/period, *hi-*lo, gap};
}

struct Reference { double conduit, distalR1; };
Reference referenceAtDiastole(Artery& v, double pd) {
    // Eqs. (15),(19). Use the same state for Ad and cd. Never change solver c0Interface.
    requireWK(v.M > 0 && positive(v.rho) && positive(v.Length), "Invalid artery geometry");
    const double span = v.xInterface[v.M] - v.xInterface[0];
    requireWK(positive(span), "Invalid mesh length");
    double total = 0.0, previous = 0.0, z = 0.0;
    for (int k = 0; k <= v.M; ++k) {
        const double a0 = v.A0Interface[k], b = v.betaInterface[k];
        const double pe = v.Pext[std::min(k,v.M-1)];
        requireWK(positive(a0) && positive(b) && (v.isVein() || pd-pe-v.Pdiastole > -b),
                  "Invalid tube-law reference");
        const double ad = v.getAfromP(pd, a0, b, pe, v.Pdiastole);
        const double cd = v.getWaveSpeed(ad, a0, b, v.rho);
        requireWK(positive(ad) && positive(cd), "Invalid Ad or cd");
        const double density = ad/(v.rho*cd*cd);
        if (k > 0) {
            // Extend Eq. (19) to tapers by trapezoidal quadrature over physical length L.
            const double dx = (v.xInterface[k]-v.xInterface[k-1])*v.Length/span;
            requireWK(positive(dx), "Non-increasing interface coordinates");
            total += 0.5*(previous + density)*dx;
        }
        previous = density;
        if (k == v.M) z = v.rho*cd/ad;
    }
    requireWK(positive(total) && positive(z), "Invalid conduit compliance or impedance");
    return {total, z};
}

struct Outlet { int id; double fraction, r1, estimate=0., requested=0.; };
struct Totals { double rt, ct; };

void applyWK(Artery* a[], const std::vector<Outlet>& outlets, Totals p, double conduit) {
    const double cp = p.ct - conduit;
    requireWK(positive(p.rt) && positive(cp), "Require RT > 0 and CT > conduit compliance");
    for (const auto& o : outlets) {
        const double total = p.rt/o.fraction;             // (14)
        const double r2 = total - o.r1;                   // (15)
        if (!positive(r2)) throw std::runtime_error("Nonpositive R2 on " + a[o.id]->name);
        const double cj = cp*p.rt/r2;                     // (18),(20),(21)
        requireWK(positive(cj), "Invalid terminal compliance");
        auto& v = *a[o.id];
        v.R_TOT = total;
        v.R1 = o.r1;
        v.R2 = r2;
        v.Cc = cj; // Project Cc = terminal Cj. Paper Cc = conduit.
    }
}

using eon::cardio1d::TerminalPeriod;
using eon::cardio1d::TerminalLoad;

TerminalLoad law(const Artery& v) { return {v.R1,v.R2,v.Cc,v.Pout}; }

// Evaluate the periodic capacitor pressure at t=0 of a load driven by the
// prescribed inlet times its requested mean fraction. No vessel state is reset.
void seedLoads(Artery* artery[], std::vector<Outlet>& outlets, const NetNode& inlet,
               double period, const std::string& mode, int iter) {
    if (mode=="carry" || (iter>0 && mode=="inlet_periodic")) return;
    const auto& t=inlet.profileData[0];
    const auto& q=inlet.profileData[1];
    for (auto& o:outlets) {
        auto& v=*artery[o.id];
        TerminalPeriod response(law(v));
        for (size_t k=1;k<t.size();++k)
            response.linear(t[k]-t[k-1],o.requested*q[k-1],o.requested*q[k]);
        if (t.back()<period)
            response.linear(period-t.back(),o.requested*q.back(),o.requested*q.front());
        const double estimate=response.periodicPc();
        // For later evaluations retain the deviation from the preceding
        // surrogate. The independent cold start never calls seedLoads.
        v.Pc=iter==0 ? estimate : v.Pc+(estimate-o.estimate);
        requireWK(std::isfinite(v.Pc),"Invalid warm-start capacitor pressure");
        o.estimate=estimate;
    }
}

// Record the actual accepted terminal fluxes, including the shortened CFL step.
// The fixed point assumes that this one beat of flow is replayed indefinitely.
// A network with feedback still needs the separate pressure and cold-start tests.
class LoadAudit {
    struct Record {
        const Artery& v;
        const Outlet& outlet;
        double initial;
        TerminalPeriod map;
    };
    std::ofstream stream;
    std::vector<Record> records;
    const std::vector<Outlet>& outlets;
    double scale, splitTol;
    int inletId;
    const Artery* inlet=nullptr;
    long double volumeIn=0.;
    std::vector<eon::cardio1d::FlowShare> shares;
    double worstSplit=0.;
    std::size_t steps=0;

public:
    LoadAudit(const std::filesystem::path& directory, const std::vector<Outlet>& ends,
              double pd, double split, int root)
        : stream(directory / "tuneWK_loads.csv"), outlets(ends), scale(pd),
          splitTol(split), inletId(root) {
        requireWK(bool(stream),"Cannot open tuneWK_loads.csv");
        records.reserve(ends.size());
        stream << std::setprecision(17)
               << "stage,iter,cycle,vessel,fraction,method,steps,T,R1,R2,Cc,Pout,tau,"
                  "Pc_start,Pc_end,Qmean,retained,Pc_periodic,Pmean,Pmean_periodic,"
                  "replay_error,residual";
        if (splitTol>0.) {
            shares.reserve(ends.size());
            stream << ",requested_fraction,Qmean_in,measured_fraction,split_error";
        }
        stream << '\n';
    }

    void begin(Artery* artery[]) {
        inlet=splitTol>0. ? artery[inletId] : nullptr;
        volumeIn=0.;
        records.clear();
        steps=0;
        for (const auto& o:outlets) {
            const auto& v=*artery[o.id];
            records.push_back({v,o,v.Pc,TerminalPeriod(law(v))});
        }
    }
    void sample(double dt) {
        ++steps;
        if (inlet) volumeIn+=static_cast<long double>(inlet->Q0Star)*dt;
        for (auto& r:records)
            r.map.held(dt,r.v.QMStar,r.v.wk3Integration==Artery::WK3Integration::exponentialMean);
    }
    double finish(bool cold, int iter, int cycle) {
        double worst=0.;
        shares.clear();
        worstSplit=0.;
        for (const auto& [v,o,pc0,map]:records) {
            const double change=v.Pc-pc0;
            const double periodic=map.periodicPc();
            const double replay=map.endPc(pc0)-v.Pc;
            const double pMeanInf=v.Pout+(v.R1+v.R2)*map.meanFlow();
            // Balance gives left-end mean for Euler and exact step mean
            // for exponential_mean, both at the actual held terminal flux.
            const double correction=map.tau()/map.duration()*change;
            const double residual=std::max({std::abs(change),std::abs(periodic-v.Pc),
                                            std::abs(correction)})/scale;
            requireWK(std::isfinite(pMeanInf) && std::isfinite(pMeanInf-correction) &&
                      std::isfinite(residual),"Non-finite WK3 periodicity diagnostic");
            requireWK(std::abs(replay)<=1.e-9*std::max({scale,std::abs(pc0),std::abs(v.Pc)}),
                      "WK3 replay disagrees with accepted terminal state");
            worst=std::max(worst,residual);
            stream << (cold ? "cold" : "warm") << ',' << iter << ',' << cycle << ',' << o.id
                   << ',' << o.fraction << ',' << (v.wk3Integration==Artery::WK3Integration::exponentialMean
                                                    ? "exponential_mean" : "explicit_euler")
                   << ',' << steps << ',' << map.duration() << ',' << v.R1 << ',' << v.R2
                   << ',' << v.Cc << ',' << v.Pout << ',' << map.tau() << ',' << pc0 << ','
                   << v.Pc << ',' << map.meanFlow() << ',' << map.retained() << ',' << periodic
                   << ',' << pMeanInf-correction << ',' << pMeanInf << ',' << replay << ','
                   << residual;
            if (inlet) {
                const double inflow=static_cast<double>(volumeIn/map.duration());
                requireWK(positive(inflow),"WK3 split correction requires a positive mean inlet flow");
                const double measured=map.meanFlow()/inflow;
                const double error=std::abs(measured/o.requested-1.);
                requireWK(std::isfinite(error),"Non-finite WK3 split residual");
                shares.push_back({o.fraction,o.requested,measured,o.r1});
                worstSplit=std::max(worstSplit,error);
                stream << ',' << o.requested << ',' << inflow << ',' << measured << ',' << error;
            }
            stream << '\n';
        }
        requireWK(bool(stream),"Failed to write tuneWK_loads.csv");
        return worst;
    }
    bool splitReady() const { return splitTol==0. || worstSplit<splitTol; }
    std::vector<double> correctSplit(double rt, double relaxation) const {
        return eon::cardio1d::correctedShares(shares,rt,relaxation);
    }
    void close() {
        stream.close();
        requireWK(bool(stream),"Failed to close tuneWK_loads.csv");
    }
};

struct Pressures {
    double pd = std::numeric_limits<double>::infinity();
    double ps = -std::numeric_limits<double>::infinity();
    double pulse() const { return ps - pd; }
};

Pressures oneCycle(VesselPlan& plan, std::vector<NetNode>& nodes,
                   TimeInfo& clock, bool fixed, Artery& target, bool distal, LoadAudit* loads) {
    if (loads) loads->begin(plan.data());
    Pressures out;
    const int face = distal ? target.M : 0;
    const int cell = distal ? target.M - 1 : 0;
    bool complete;
    do {
        complete = plan.advanceClock(clock, fixed);
        plan.advanceOneStep(clock, nodes);
        if (loads) loads->sample(clock.dt);
        // Euler consumes the face states without overwriting them.
        const double area = distal ? target.AMStar : target.A0Star;
        requireWK(positive(area), "Invalid target area");
        const double pressure = target.getPressure(area, target.A0Interface[face],
            target.betaInterface[face], target.Pext[cell], target.Pdiastole);
        requireWK(std::isfinite(pressure), "Non-finite target pressure");
        out.pd = std::min(out.pd, pressure);
        out.ps = std::max(out.ps, pressure);
    } while (!complete);
    requireWK(positive(out.pulse()), "Zero or invalid simulated pulse pressure");
    return out;
}

YAML::Node tunedConfig(const YAML::Node& config, Artery* a[], const std::vector<Outlet>& outlets) {
    YAML::Node result = YAML::Clone(config);
    result.remove("tuneWindKessel");
    for (const auto& o : outlets) {
        auto node = result["network"][o.id];
        node.remove("R_TOT");
        node.remove("flowPercent");
        node["outletType"] = "wk3";
        node["R1"] = a[o.id]->R1;
        node["R2"] = a[o.id]->R2;
        node["Cc"] = a[o.id]->Cc;
    }
    // Exercise the serialized parameter values used by an independent run.
    return YAML::Load(YAML::Dump(result));
}

struct Criteria {
    double pd, pulse, tolerance, periodicTol, loadTol, finalLoadTol;
    int coldMinCycles, maxCycles;

    bool loadsReady(double residual, bool confirming) const {
        return (loadTol==0. || residual<loadTol) &&
               (!confirming || finalLoadTol==0. || residual<finalLoadTol);
    }

    bool meetsTargets(const Pressures& now) const {
        return std::abs(pd-now.pd)/pd<tolerance && std::abs(pulse-now.pulse())/pulse<tolerance;
    }

    double drift(const Pressures& now, const Pressures& previous) const {
        return std::max(std::abs(now.pd-previous.pd)/pd,
                        std::abs(now.pulse()-previous.pulse())/pulse);
    }
};

// Good Broyden, Eq. (4.3) of Broyden (1965), in log coordinates for
// RT - max(f_j R1_j) and CT - conduit. Both slacks must remain positive.
// Start or reset with the local uncoupled sensitivities of Xiao (22)-(23).
class WKSecant {
    struct Pair { double x,y; };
    struct Matrix {
        double a,b,c,d;
        double determinant() const { return a*d-b*c; }
        bool usable() const {
            const double norm=std::max({std::abs(a),std::abs(b),std::abs(c),std::abs(d)});
            const double det=determinant();
            return std::isfinite(det) && std::abs(det)>1.e-8*norm*norm;
        }
        void secant(Pair s, Pair y) {
            const double n=s.x*s.x+s.y*s.y;
            const double u=(y.x-a*s.x-b*s.y)/n, v=(y.y-c*s.x-d*s.y)/n;
            a+=u*s.x;
            b+=u*s.y;
            c+=v*s.x;
            d+=v*s.y;
        }
    };
    Matrix jac{};
    Pair previous{}, last{};
    bool valid=false;

public:
    Totals next(Totals p, double rmin, double conduit, const Inflow& q, double volume,
                const Pressures& current, const Criteria& goal) {
        const Pair slack{p.rt-rmin,p.ct-conduit};
        requireWK(positive(slack.x) && positive(slack.y),"Invalid WK3 calibration domain");
        const Pair error{(current.pd-goal.pd)/goal.pd,(current.pulse()-goal.pulse)/goal.pulse};
        const Matrix initial{q.mean*slack.x/goal.pd,0.,0.,
                             -current.pulse()*current.pulse()*slack.y/(volume*goal.pulse)};
        requireWK(positive(initial.a) && positive(-initial.d),"Invalid WK3 initial sensitivity");
        if (valid) {
            const Pair s{std::log(slack.x/previous.x),std::log(slack.y/previous.y)};
            if (s.x*s.x+s.y*s.y>1.e-20 &&
                std::hypot(error.x,error.y)<=1.5*std::hypot(last.x,last.y))
                jac.secant(s,{error.x-last.x,error.y-last.y});
            else jac=initial;
        } else jac=initial;
        if (!jac.usable()) jac=initial;
        const double det=jac.determinant();
        Pair step=jac.usable() ? Pair{(jac.b*error.y-jac.d*error.x)/det,
                                      (jac.c*error.x-jac.a*error.y)/det}
                               : Pair{-error.x/initial.a,-error.y/initial.d};
        const double bound=std::max(std::abs(step.x),std::abs(step.y));
        requireWK(std::isfinite(bound),"Invalid WK3 secant direction");
        const double cap=std::log(1.5);
        const double scale=bound>cap ? cap/bound : 1.;
        previous=slack;
        last=error;
        valid=true;
        return {rmin+slack.x*std::exp(scale*step.x),conduit+slack.y*std::exp(scale*step.y)};
    }
};

// Use fresh vessels, inlet data, terminal capacitor pressures and an independent
// clock. The forward run retains its warm state throughout this check.
int validateColdStart(const YAML::Node& config, TimeInfo clock, bool fixed,
                      int target, bool distal, const Criteria& goal,
                      const std::filesystem::path& directory, LoadAudit* loads, int iter) {
    const auto net = config["network"];
    std::vector<NetNode> nodes;
    Options options{};
    makeTopology(net, nodes);
    setInletOutletType(net, nodes, options);
    setJunctionsType(config, nodes);
    VesselPlan plan(config);
    const auto& view = plan.view();
    initialOutlet(net, plan.data(), nodes, clock);
    plan.beginDeviceWindow(fixed, clock.CFL);
    clock.step = 0;
    clock.cycle = 0;
    clock.tstart = 0.0;
    std::ofstream log(directory / "tuneWK_validation.log");
    requireWK(bool(log), "Cannot open cold-start log");
    log << std::setprecision(17)
        << "cycle\tPd\tPs\tPulse\tPd_error\tPulse_error\tdrift\n";
    Pressures previous;
    while (clock.cycle < goal.maxCycles) {
        const auto current = oneCycle(plan, nodes, clock, fixed, *view.at(target), distal, loads);
        const double residual=loads ? loads->finish(true,iter,clock.cycle) : 0.;
        const double drift = goal.drift(current, previous);
        const double ePd = std::abs(goal.pd-current.pd)/goal.pd;
        const double ePulse = std::abs(goal.pulse-current.pulse())/goal.pulse;
        log << clock.cycle << '\t' << current.pd << '\t' << current.ps << '\t'
            << current.pulse() << '\t' << ePd << '\t' << ePulse << '\t' << drift << '\n';
        if (clock.cycle >= goal.coldMinCycles && goal.loadsReady(residual,true) && (!loads || loads->splitReady()) &&
            drift < goal.periodicTol && std::max(ePd,ePulse) < goal.tolerance) {
            log.close();
            requireWK(bool(log), "Failed to write cold-start log");
            return clock.cycle;
        }
        previous = current;
    }
    throw std::runtime_error("Cold-start verification failed within maxCycles, check targets or raise maxCycles");
}
} // namespace

void tuneWK(const YAML::Node& config, Artery* artery[], std::vector<NetNode>& nodes,
            TimeInfo& timeInfo) {
    VesselPlan plan(artery, static_cast<int>(config["network"].size()));
    tuneWK(config, artery, nodes, timeInfo, plan);
}

void tuneWK(const YAML::Node& config, Artery* artery[], std::vector<NetNode>& nodes,
            const TimeInfo& timeInfo, VesselPlan& plan,
            const std::filesystem::path& directory) {
    const auto opt = config["tuneWindKessel"];
    const auto net = config["network"];
    const auto solver = config["solver"];
    const int n = static_cast<int>(net.size());
    const double pd = opt["Pd"].as<double>(), ps = opt["Ps"].as<double>();
    const double pulseTarget = ps-pd;
    const double pm = opt["Pm"] ? opt["Pm"].as<double>() : pd + pulseTarget/3.0;
    const int attempts = configValue(opt, "maxIter", 20, "tuneWindKessel");
    const double tol = configValue(opt, "tolerance", 0.01, "tuneWindKessel");
    const double cycleTol = configValue(opt, "periodicTol", std::min(0.001,tol*0.1), "tuneWindKessel");
    const int minCycles = configValue(opt, "minCycles", std::max(2,timeInfo.cycles), "tuneWindKessel");
    const int maxCycles = configValue(opt, "maxCycles", std::max(40,minCycles), "tuneWindKessel");
    const int coldMin = configValue(opt, "coldMinCycles", std::max(minCycles,timeInfo.cycles), "tuneWindKessel");
    const auto warmStart = configValue(opt, "warmStart", std::string("carry"), "tuneWindKessel");
    const auto update = configValue(opt,"update",std::string("xiao"),"tuneWindKessel");
    requireWK(update=="xiao" || update=="broyden","Invalid tuneWindKessel.update");
    const double loadTol = configValue(opt, "loadTol", 0., "tuneWindKessel");
    // Reserve a stricter gate for candidates within the target window.
    // This reduces premature acceptance when slow loads are still settling.
    const double splitTol=configValue(opt,"splitTol",0.,"tuneWindKessel");
    const double relaxation=configValue(opt,"splitRelaxation",1.,"tuneWindKessel");
    requireWK(!opt["splitTol"] || (positive(splitTol) && splitTol<1.),"Invalid tuneWindKessel.splitTol");
    requireWK(positive(relaxation) && relaxation<=1. && (!opt["splitRelaxation"] || splitTol>0.),
              "Invalid tuneWindKessel.splitRelaxation");
    const bool guard = warmStart!="carry" || loadTol>0. || update=="broyden" || splitTol>0.;
    const double finalTol = configValue(opt, "finalLoadTol",
        guard ? std::min({.1*cycleTol,.01*tol,splitTol>0. ? .1*splitTol : 1.}) : 0., "tuneWindKessel");
    const bool report = configValue(opt, "reportLoads", false, "tuneWindKessel");
    requireWK(warmStart=="carry" || warmStart=="inlet_periodic" || warmStart=="inlet_shift",
              "Invalid tuneWindKessel.warmStart");
    requireWK(!opt["loadTol"] || positive(loadTol), "Invalid tuneWindKessel.loadTol");
    requireWK((!guard && !opt["finalLoadTol"]) || positive(finalTol), "Invalid tuneWindKessel.finalLoadTol");
    requireWK(coldMin>=std::max(minCycles,timeInfo.cycles) && coldMin<=maxCycles,
              "Invalid tuneWindKessel.coldMinCycles");
    const Criteria goal{pd, pulseTarget, tol, cycleTol, loadTol, finalTol, coldMin, maxCycles};
    const bool fixed = solver["dt"] || solver["nsteps"];
    requireWK(positive(pd) && positive(pulseTarget) && pm >= pd && pm <= ps, "Check Pd, Ps and Pm");
    requireWK(positive(tol) && positive(cycleTol) && attempts > 0 &&
              minCycles >= 2 && maxCycles >= std::max(minCycles, timeInfo.cycles), "Invalid convergence controls");
    requireWK(positive(timeInfo.Period) && (fixed ? timeInfo.tmstps > 0 :
              positive(timeInfo.CFL) && timeInfo.CFL <= 1), "Invalid solver time settings");
    requireWK(!config["Pressurization"] && config["testCase"].as<std::string>("default") == "default",
              "tuneWK requires a standard run without Pressurization");
    const NetNode* inlet = nullptr;
    std::vector<Outlet> outlets;
    for (const auto& node : nodes) {
        if (node.nodeType == NodeBase::INLET) {
            requireWK(!inlet && node.boundaryType == NodeBase::FLOW &&
                      node.daughterArteries.size() == 1, "Expected exactly one prescribed flow inlet");
            inlet = &node;
        } else if (node.nodeType == NodeBase::OUTLET) {
            requireWK(node.boundaryType == NodeBase::WINDKESSEL && node.fatherArteries.size() == 1,
                      "All terminal boundaries must already be wk3");
            outlets.push_back({node.fatherArteries[0],0.0,0.0});
        }
    }
    requireWK(inlet && !outlets.empty(), "Missing inlet or outlets");
    requireWK(splitTol==0. || outlets.size()>1, "splitTol requires multiple WK3 outlets");
    const auto q = flowStats(*inlet,opt,timeInfo.Period);
    const double volume = q.amplitude*q.deltaT;
    int target = inlet->daughterArteries[0];
    if (opt["targetVessel"]) {
        const auto label = opt["targetVessel"].as<std::string>();
        target = -1;
        for (int i = 0; i < n; ++i) {
            if (net[i]["label"].as<std::string>("") == label) {
                requireWK(target < 0, "Duplicate targetVessel label");
                target = i;
            }
        }
        requireWK(target >= 0, "Unknown targetVessel");
    }
    const auto side = opt["targetSide"].as<std::string>("inlet");
    requireWK(side == "inlet" || side == "outlet", "Unknown targetSide");
    double conduit = 0.0;
    std::vector<double> r1(n);
    for (int i = 0; i < n; ++i) {
        // Optional local diastolic pressure in the same pressure reference as the target.
        const double localPd = net[i]["wkPd"] ? net[i]["wkPd"].as<double>() : pd;
        const auto ref = referenceAtDiastole(*artery[i],localPd);
        conduit += ref.conduit;
        r1[i] = ref.distalR1;
    }
    const double pout = artery[outlets.front().id]->Pout;
    double sum = 0.0;
    for (auto& o : outlets) {
        requireWK(artery[o.id]->Pout == pout, "Eq. (13) assumes a common downstream pressure");
        o.fraction = net[o.id]["flowPercent"] ? net[o.id]["flowPercent"].as<double>()
                                              : (outlets.size() == 1 ? 1.0 : 0.0);
        requireWK(positive(o.fraction) && o.fraction <= 1.0, "Invalid or missing flowPercent");
        sum += o.fraction;
        o.r1 = r1[o.id];
    }
    requireWK(std::abs(sum-1.0) < 1.e-6, "Outlet flow fractions must sum to one");
    for (auto& o : outlets) {
        o.fraction /= sum;
        o.requested=o.fraction;
    }
    const double rt = (pm-pout)/q.mean;                     // (13)
    requireWK(positive(rt), "Invalid initial RT");
    Totals p{rt, opt["tau"] ? opt["tau"].as<double>()/rt  // (16)
                           : volume/pulseTarget};          // (17)
    std::ofstream log(directory / "tuneWK.log");
    requireWK(bool(log), "Cannot open tuneWK.log");
    log << std::setprecision(17) << "# target=" << artery[target]->name << "/" << side
        << " Qmean=" << q.mean << " dQ=" << q.amplitude << " deltaT=" << q.deltaT
        << " Pm=" << pm << " Pout=" << pout << "\n"
        << "iter\tRT\tCT\tC0ALL\tCp\tPs\tPd\tPulse\tPd_error\tPulse_error\tcycles\tdrift\n";
    std::optional<LoadAudit> audit;
    if (report || finalTol>0.) audit.emplace(directory,outlets,pd,splitTol,inlet->daughterArteries[0]);
    auto* loads=audit ? &*audit : nullptr;
    TimeInfo clock = timeInfo; // Maintain the caller's dt, counters and output interval.
    clock.step = 0;
    clock.cycle = 0;
    clock.tstart = 0.0;
    WKSecant secant;
    double rmin=0.;
    for (const auto& o:outlets) rmin=std::max(rmin,o.fraction*o.r1);
    for (int iter = 0; iter < attempts; ++iter) {
        applyWK(artery,outlets,p,conduit);
        seedLoads(artery,outlets,*inlet,timeInfo.Period,warmStart,iter);
        Pressures previous, current;
        double drift = std::numeric_limits<double>::infinity();
        int cycle = 0;
        bool confirming=false;
        // Engineering convergence guard. Keep the physical state warm across complete cycles.
        for (cycle = 1; cycle <= maxCycles; ++cycle) {
            current = oneCycle(plan, nodes, clock, fixed, *artery[target], side == "outlet", loads);
            const double residual=loads ? loads->finish(false,iter,cycle) : 0.;
            if (cycle >= 2) {
                drift = goal.drift(current, previous);
                if (cycle >= minCycles && drift < cycleTol) {
                    // Once a candidate enters the target window, finish the
                    // stricter check even if a later beat leaves that window.
                    confirming=confirming || goal.meetsTargets(current);
                    if (goal.loadsReady(residual,confirming)) break;
                }
            }
            previous = current;
        }
        requireWK(cycle <= maxCycles, finalTol>0. ?
                  "Pressure extrema or WK3 loads did not stabilize within maxCycles" :
                  "Pressure extrema did not stabilize within maxCycles");
        const double dPd = pd-current.pd, dPulse = pulseTarget-current.pulse();
        const double ePd = std::abs(dPd)/pd, ePulse = std::abs(dPulse)/pulseTarget;
        log << iter << '\t' << p.rt << '\t' << p.ct << '\t' << conduit << '\t' << p.ct-conduit
            << '\t' << current.ps << '\t' << current.pd << '\t' << current.pulse() << '\t'
            << ePd << '\t' << ePulse << '\t' << cycle << '\t' << drift << std::endl;
        requireWK(bool(log), "Failed to write tuneWK.log");
        if (ePd < tol && ePulse < tol && loads && !loads->splitReady()) {
            // Only identify the relative outlet conductances at a settled
            // pressure target. A changed distribution invalidates the old secant.
            if (iter+1==attempts) break;
            const auto corrected=loads->correctSplit(p.rt,relaxation);
            rmin=0.;
            for (size_t j=0;j<outlets.size();++j) {
                outlets[j].fraction=corrected[j];
                rmin=std::max(rmin,corrected[j]*outlets[j].r1);
            }
            secant=WKSecant{};
            continue;
        }
        if (ePd < tol && ePulse < tol) {
            log.close();
            requireWK(bool(log), "Failed to close tuneWK.log");
            auto result = tunedConfig(config, artery, outlets);
            const int cycles = validateColdStart(result, timeInfo, fixed, target,
                                                 side == "outlet", goal, directory, loads, iter);
            if (loads) loads->close();
            result["solver"]["cycles"] = cycles;
            result["solver"]["outputCycles"] = cycles - (timeInfo.cycles - timeInfo.outputCycles);
            const auto name = result["project_name"].as<std::string>("default") + "_new.yaml";
            std::ofstream output(directory / name);
            output << result << '\n';
            output.close();
            requireWK(bool(output), "Failed to write tuned YAML");
            std::cout << "Cold-start verification passed at cycle " << cycles << "\n";
            std::cout << "tuneWK converged after " << iter+1 << " evaluations\n";
            return;
        }
        if (iter+1 == attempts) break;
        if (update=="broyden") p=secant.next(p,rmin,conduit,q,volume,current,goal);
        else {
            p.rt += dPd/q.mean;                                 // (22)
            p.ct -= volume*dPulse/(current.pulse()*current.pulse()); // (23)
        }
    }
    throw std::runtime_error("maxIter exhausted. No converged YAML written");
}
