// Xiao, Alastruey & Figueroa (2014), Sec. 2.5.
// SI units throughout. Build this translation unit without -ffast-math.
#include "tuneWK.h"
#include "VesselPlan.h"
#include "ConfigValue.h"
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

struct Outlet { int id; double fraction, r1; };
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

struct Pressures {
    double pd = std::numeric_limits<double>::infinity();
    double ps = -std::numeric_limits<double>::infinity();
    double pulse() const { return ps - pd; }
};

Pressures oneCycle(VesselPlan& plan, std::vector<NetNode>& nodes,
                   TimeInfo& clock, bool fixed, Artery& target, bool distal) {
    Pressures out;
    const int face = distal ? target.M : 0;
    const int cell = distal ? target.M - 1 : 0;
    bool complete;
    do {
        complete = plan.advanceClock(clock, fixed);
        plan.advanceOneStep(clock, nodes);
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
    double pd, pulse, tolerance, periodicTol;
    int minCycles, maxCycles;

    double drift(const Pressures& now, const Pressures& previous) const {
        return std::max(std::abs(now.pd-previous.pd)/pd,
                        std::abs(now.pulse()-previous.pulse())/pulse);
    }
};

// Use fresh vessels, inlet data, terminal capacitor pressures and an independent
// clock. The forward run retains its warm state throughout this check.
int validateColdStart(const YAML::Node& config, TimeInfo clock, bool fixed,
                      int target, bool distal, const Criteria& goal,
                      const std::filesystem::path& directory) {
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
        const auto current = oneCycle(plan, nodes, clock, fixed, *view.at(target), distal);
        const double drift = goal.drift(current, previous);
        const double ePd = std::abs(goal.pd-current.pd)/goal.pd;
        const double ePulse = std::abs(goal.pulse-current.pulse())/goal.pulse;
        log << clock.cycle << '\t' << current.pd << '\t' << current.ps << '\t'
            << current.pulse() << '\t' << ePd << '\t' << ePulse << '\t' << drift << '\n';
        if (clock.cycle >= std::max(clock.cycles, goal.minCycles) &&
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
    const Criteria goal{pd, pulseTarget, tol, cycleTol, minCycles, maxCycles};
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
    for (auto& o : outlets) o.fraction /= sum;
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
    TimeInfo clock = timeInfo; // Maintain the caller's dt, counters and output interval.
    clock.step = 0;
    clock.cycle = 0;
    clock.tstart = 0.0;
    for (int iter = 0; iter < attempts; ++iter) {
        applyWK(artery,outlets,p,conduit);
        Pressures previous, current;
        double drift = std::numeric_limits<double>::infinity();
        int cycle = 0;
        // Engineering convergence guard. Keep the physical state warm across complete cycles.
        for (cycle = 1; cycle <= maxCycles; ++cycle) {
            current = oneCycle(plan, nodes, clock, fixed, *artery[target], side == "outlet");
            if (cycle >= 2) {
                drift = goal.drift(current, previous);
                if (cycle >= minCycles && drift < cycleTol) break;
            }
            previous = current;
        }
        requireWK(cycle <= maxCycles, "Pressure extrema did not stabilize within maxCycles");
        const double dPd = pd-current.pd, dPulse = pulseTarget-current.pulse();
        const double ePd = std::abs(dPd)/pd, ePulse = std::abs(dPulse)/pulseTarget;
        log << iter << '\t' << p.rt << '\t' << p.ct << '\t' << conduit << '\t' << p.ct-conduit
            << '\t' << current.ps << '\t' << current.pd << '\t' << current.pulse() << '\t'
            << ePd << '\t' << ePulse << '\t' << cycle << '\t' << drift << std::endl;
        requireWK(bool(log), "Failed to write tuneWK.log");
        if (ePd < tol && ePulse < tol) {
            log.close();
            requireWK(bool(log), "Failed to close tuneWK.log");
            auto result = tunedConfig(config, artery, outlets);
            const int cycles = validateColdStart(result, timeInfo, fixed, target,
                                                 side == "outlet", goal, directory);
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
        p.rt += dPd/q.mean;                                 // (22)
        p.ct -= volume*dPulse/(current.pulse()*current.pulse()); // (23)
    }
    throw std::runtime_error("maxIter exhausted. No converged YAML written");
}
