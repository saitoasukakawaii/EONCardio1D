#include "eoncardio1d/ShockNetwork.hpp"
#include "eoncardio1d/ShockWindkessel.hpp"
#include "eoncardio1d/ShockCirculation.hpp"
#include "eoncardio1d/ShockImplicit.hpp"
#include "eoncardio1d/ShockGauss.hpp"
#include "eoncardio1d/ShockTracker.hpp"
#include "eoncardio1d/FrontNetwork.hpp"
#include "eoncardio1d/JunctionDriver.hpp"
#include "eoncardio1d/Port.hpp"
#include "eoncardio1d/RegulationConfig.hpp"
#include "RunOutput.h"
#include "VesselPlan.h"
#include <iomanip>
#include <fstream>

namespace eon::cardio1d::shockfv {
#ifndef USE_ADIOS2
namespace {
struct Terminal {
    Artery *v;
    bool start;
    std::string kind;
    U initial;
    Law law;
    double value = 0, pc = 0, r1 = 0, r2 = 0, cc = 0, distal = 0;
    double first = 0, change = 0, net = 0, drained = 0;
    std::array<WKStep, 2> wk{};
    SDIRKLoad second;
    std::optional<regulation::Controller> controller;
    double referenceR2 = 0., meanPressure = 0.;
    std::size_t outletId = 0;
    bool hasWK() const { return kind == "wk3" || kind == "wk3_implicit" || kind == "wk3_sdirk2"; }
    NetNode *node;
    Terminal(Artery *vessel, bool inlet, const YAML::Node &def, NetNode *n, double period)
        : v(vessel), start(inlet), kind(def[start ? "inlet" : "outletType"].as<std::string>("transmissive")),
          node(n) {
        int j = start ? 0 : v->M - 1;
        initial = {v->Aold[j], v->Qold[j]};
        law = {v->A0[j], v->beta[j], v->Pext[j] + v->Pdiastole, v->rho, v->isVein()};
        if (hasWK() && !start) {
            r1 = def["R1"].as<double>();
            r2 = def["R2"].as<double>();
            cc = def["Cc"].as<double>();
            distal = def["Pout"].as<double>(0.);
            pc = def["PcInit"].as<double>(law.p(initial.a) - r1 * initial.q);
            if (!(r1 > 0 && r2 > 0 && cc > 0 && std::isfinite(r1 + r2 + cc + distal + pc)) ||
                def["inlet_impedance_matching"].as<bool>(false))
                throw std::invalid_argument("shock wk3 needs fixed positive R1 R2 Cc");
        } else if (kind == "Q" || kind == "P") {
            if (start && def["inlet file"]) {
                node->readProfileData(def["inlet file"].as<std::string>());
                const auto &t = node->profileData[0];
                if (!node->increasingProfile || t.front() != 0. || t.back() > period * (1. + 1.e-12))
                    throw std::invalid_argument("shock inlet times must increase from zero within Period");
            } else
                value = def[start ? "inletValue" : "outletValue"].as<double>();
        } else if (kind == "reflection" && !start) {
            value = def["RT"].as<double>(0.);
            if (!(std::abs(value) <= 1.))
                throw std::invalid_argument("invalid RT");
        } else if (kind != "transmissive" && kind != "fixed" && kind != "wall" && kind != "circulation" &&
                   kind != "reservoir")
            throw std::invalid_argument(v->name + ": unsupported shock boundary " + kind);
    }
    double limit() const {
        return kind == "wk3" ? .45 * cc / (1 / r1 + 1 / r2) : std::numeric_limits<double>::infinity();
    }
    double profile(double t, double period) const {
        if (node->profileData.empty())
            return value;
        const auto &ts = node->profileData[0];
        const auto &y = node->profileData[1];
        if (ts.size() == 1)
            return y.front();
        t = std::fmod(t, period);
        auto it = std::lower_bound(ts.begin() + 1, ts.end(), t);
        if (it == ts.end())
            return y.back() + (t - ts.back()) * (y.front() - y.back()) / (period - ts.back());
        auto j = std::size_t(it - ts.begin());
        return y[j - 1] + (t - ts[j - 1]) * (y[j] - y[j - 1]) / (ts[j] - ts[j - 1]);
    }
    void solve(int stage, double tau, double dt, double time, double period, double cfl) {
        if (!stage) {
            net = change = drained = 0.;
        }
        End end = start ? End::inlet : End::outlet;
        double sign = axialSign(end);
        if (kind == "circulation") {
            net += .5 * dt * sign * (start ? v->Q0Star : v->QMStar);
            return;
        }
        U z = start ? U{v->cellAl_hat.front(), v->cellQl_hat.front()}
                    : U{v->cellAr_hat.back(), v->cellQr_hat.back()};
        const auto inv = [&](double a) {
            return law.venous ? vein::invariant(a, law.a0, law.k, law.rho) : 4 * law.c(a);
        };
        const auto c = [&](double a) { return law.c(a); };
        const auto p = [&](double a) { return law.p(a); };
        const auto area = [&](double pressure) { return inverse(law, pressure); };
        if (kind == "fixed")
            z = initial;
        else if (kind == "reservoir") {
            // Prescribe only the exterior state. The trace and its power
            // must respect the direction of the waves at the boundary.
            U face{};
            auto f = homogeneous(start ? initial : z, start ? z : initial, law, nullptr, &face);
            double limit = cfl * v->dx / f.speed;
            if (dt > limit * (1. + 1.e-12))
                throw Retry("reservoir face CFL", limit);
            z = face;
        } else if (kind == "wall") {
            // Mirror Riemann data. The trace has u=0 on the compressive or expansive branch.
            const double target = sign * z.u();
            double lo = z.a, hi = z.a;
            for (int k = 0; law.wave(lo, z.a).f > target; ++k) {
                if (k == 100)
                    throw std::domain_error("wall rarefaction reaches vacuum");
                lo *= .5;
            }
            for (int k = 0; law.wave(hi, z.a).f < target; ++k) {
                if (k == 100)
                    throw std::domain_error("invalid wall shock");
                hi *= 2;
            }
            for (int k = 0; k < 55 && lo < hi; ++k) {
                double mid = .5 * (lo + hi);
                if (law.wave(mid, z.a).f > target)
                    hi = mid;
                else
                    lo = mid;
            }
            z = {.5 * (lo + hi), 0};
        } else if (kind == "reflection") {
            if (std::abs(z.u()) >= c(z.a))
                throw std::domain_error("reflection needs subcritical data");
            double ref = inv(law.a0), w = z.u() + inv(z.a) - ref;
            double I = ref + .5 * (1 + value) * w;
            if (!law.venous && I <= 0)
                throw std::domain_error("invalid reflected arterial invariant");
            double a = law.venous ? vein::areaFromInvariant(I, law.a0, law.k, law.rho)
                                  : law.a0 * std::pow(I / ref, 4);
            z = {a, a * .5 * (1 - value) * w};
            if (std::abs(z.u()) >= c(z.a))
                throw std::domain_error("supercritical reflected trace");
        } else if (kind == "wk3_sdirk2") {
            z = second.solve(stage, z, law, dt, r1, r2, cc, distal, pc);
            drained += .5 * dt * second.stage[stage].distalFlow;
        } else if (kind == "wk3_implicit") {
            wk[stage] = implicitWK(z, law, .5 * dt, r1, r2, cc, distal, stage ? wk[0].pc : pc);
            change = wk[stage].pc - pc;
            drained += .5 * dt * wk[stage].distalFlow;
            z = wk[stage].trace;
        } else if (kind == "wk3") {
            const double pressure = pc + (stage ? dt * first : 0);
            auto f = solveImpedancePort(end, pressure, r1, z.a, z.q, law.rho, inv, c, p);
            const double distalFlow = (pressure - distal) / r2;
            const double slope = (f.outflow - distalFlow) / cc;
            if (!stage)
                first = slope;
            change += .5 * dt * slope;
            drained += .5 * dt * distalFlow;
            if (!std::isfinite(pc + change))
                throw std::domain_error("invalid WK3 stage");
            z = {f.area, f.outflow};
        } else if (kind == "P" || kind == "Q") {
            double data = profile(time + tau * dt, period);
            if (kind == "Q")
                data *= sign;
            auto f = solvePort(end, kind == "P" ? Control::pressure : Control::outflow, data, z.a, z.q,
                               law.rho, inv, c, p, area);
            z = {f.area, sign * f.outflow};
        }
        if (controller)
            meanPressure = (stage ? meanPressure : 0.) + .5 * law.p(z.a);
        net += .5 * dt * sign * z.q;
        if (start) {
            v->A0Star = z.a;
            v->Q0Star = z.q;
        } else {
            v->AMStar = z.a;
            v->QMStar = z.q;
        }
    }
};
double volume(const std::vector<Artery *> &vessels) {
    long double out = 0.;
    for (auto *v : vessels)
        for (double a : v->Aold)
            out += a * v->dx;
    return double(out);
}
} // namespace
#endif
int run(const YAML::Node &config, TimeInfo clock, const Options &opt) {
#ifdef USE_ADIOS2
    throw std::invalid_argument("shock output requires text build");
#else
    const auto net = config["network"], s = config["solver"];
    const auto master = regulation::settings(config["regulation"]);
    VesselPlan plan(config);
    const auto &vessels = plan.view();
    std::vector<NetNode> nodes;
    makeTopology(net, nodes);
    auto cfg = YAML::Clone(config);
    cfg["solver"]["junctionRiemann"] = true;
    jrs::Driver junctions(cfg, vessels, nodes);
    std::optional<Tracer> tracer;
    if (s["shockTracer"].as<bool>(false))
        tracer.emplace(config, vessels, nodes.size());
    const double initialTracer = tracer ? tracer->inventory(vessels) : 0.;
    double maxTracerError = 0.;
    std::vector<Terminal> terminals;
    std::optional<Circulation> loop;
    if (config["circulation"]) {
        if (opt.ader)
            throw std::invalid_argument("circulation requires shockTime: ssprk2");
        loop.emplace(config["circulation"]);
    }
    const bool test = config["testCase"].as<std::string>("default") == "test1";
    for (std::size_t k = 0; k < vessels.size(); ++k) {
        const auto v = net[k];
        for (bool start : {true, false}) {
            auto &n = nodes.at(v[start ? "sn" : "tn"].as<int>() - 1);
            if (n.nodeType != (start ? NodeBase::INLET : NodeBase::OUTLET)) {
                if (v[start ? "inlet" : "outletType"])
                    throw std::invalid_argument("boundary specified at internal shock node");
                continue;
            }
            auto &b = terminals.emplace_back(vessels[k], start,
                                             test ? YAML::Load("{inlet: fixed, outletType: fixed}") : v, &n,
                                             clock.Period);
            if (b.hasWK() && (opt.ader || opt.fourth))
                throw std::invalid_argument("dynamic WK3 requires shockTime: ssprk2");
            if (b.hasWK() && master.enabled) {
                const auto p = regulation::settings(v["regulation"], master, true);
                if (p.enabled) {
                    b.controller.emplace(p, clock.Period);
                    b.referenceR2 = b.r2;
                    b.outletId = v["tn"].as<std::size_t>();
                }
            }
            if ((b.kind == "circulation") != loop.has_value())
                throw std::invalid_argument(
                    "closed circulation requires all terminals and a circulation graph");
            if (loop)
                loop->bind(b.v, b.start, b.law, v);
        }
    }
    RunFiles files;
    const auto dir = files.stage(config["outputDir"].as<std::string>("results/"));
    std::ofstream regulationLog;
    for (const auto &b : terminals) if (b.controller) {
        if (!regulationLog.is_open()) {
            regulationLog.exceptions(std::ios::badbit | std::ios::failbit);
            regulationLog.open(dir / "regulation.csv");
            regulation::writeHeader(regulationLog);
        }
        regulation::describe(std::cout, b.outletId, *b.controller, clock.FinalTime);
    }
    if (master.enabled && !regulationLog.is_open())
        std::cout << "Regulation: no active WK3 outlets in shock solver\n";
    VesselOutput output(config, vessels, dir);
    ShockTracker tracker(config, vessels, dir);
    FrontNetwork fronts(config, vessels, dir);
    std::optional<ImplicitStep> coupled;
    if (opt.midpoint)
        coupled.emplace(dir, s["implicitLedger"].as<bool>(false));
    const bool implicit = std::any_of(terminals.begin(), terminals.end(),
                                      [](const Terminal &x) { return x.kind == "wk3_implicit"; });
    std::ofstream wkLog;
    const bool sdirk =
        std::any_of(terminals.begin(), terminals.end(), [](const auto &x) { return x.kind == "wk3_sdirk2"; });
    const bool checkNodes = opt.lossy || opt.networkEntropy || opt.cellEntropy;
    const bool calibrated = s["lossFit"].IsDefined();
    const bool asymmetric = s["shockJunction"].as<std::string>("") == "asymmetric_split";
    double reLo = 608.16, reHi = 1018.66;
    if (const auto range = s["lossReRange"]) {
        if (!asymmetric || !range.IsSequence() || range.size() != 2)
            throw std::invalid_argument("lossReRange requires asymmetric_split and two bounds");
        reLo = range[0].as<double>();
        reHi = range[1].as<double>();
        if (!(0. < reLo && reLo < reHi && std::isfinite(reHi)))
            throw std::invalid_argument("invalid lossReRange");
    }
    std::ofstream cellLog;
    if (opt.cellLedger) {
        cellLog.exceptions(std::ios::failbit | std::ios::badbit);
        cellLog.open(dir / "cell_entropy.csv");
        cellLog << std::setprecision(17)
                << "step,vessel,j,dt,dx,A,eta0,eta1,Gleft,Gright,thetaL,thetaR,drag_J,Q"
                << (opt.smoothEntropy ? ",correctionL_W,correctionR_W" : "")
                << (opt.fourth ? ",integrated,viscosity\n" : "\n");
    }
    std::ofstream stageLog, nodeLog;
    std::vector<jrs::NodeFlux> nodeRows;
    if (sdirk) {
        stageLog.exceptions(std::ios::failbit | std::ios::badbit);
        stageLog.open(dir / "shock_sdirk.csv");
        stageLog << std::setprecision(17) << "time,terminal,dt,pc0,pc1,pc2,pc,p1,q1,p2,q2,work,loss,dE\n";
    }
    if (checkNodes) {
        nodeLog.exceptions(std::ios::failbit | std::ios::badbit);
        nodeLog.open(dir / "shock_nodes.csv");
        nodeLog << std::setprecision(17)
                << "step,stage,time,weight,node,vessel,split,q,Aref,H,Hnode,dp,loss_power,constraint,K,angle_"
                   "deg,design_fraction"
                << (calibrated ? ",Re_eff,in_Re_range\n" : "\n");
    }
    if (implicit) {
        wkLog.exceptions(std::ios::failbit | std::ios::badbit);
        wkLog.open(dir / "shock_wk.csv");
        wkLog << std::setprecision(17) << "time,terminal,stage,h,p,q,pc0,pc,outflow,work,loss,dE,dp\n";
    }
    std::size_t splits = 0;
    double firstSplit = -1., maxWorkResidual = 0.;
    EntropyAudit entropy;
    const bool fixed = s["nsteps"] || s["dt"];
    const double requested = clock.dt;
    const double initial = volume(vessels);
    if (loop)
        loop->open(net, dir, initial);
    double outward = 0, maxResidual = 0, maxWK = 0, minA = std::numeric_limits<double>::infinity();
    auto audit = [&] {
        for (auto *v : vessels)
            for (double a : v->Aold)
                minA = std::min(a, minA);
    };
    audit();
    std::size_t retries = 0, firstOrder = 0;
    const bool events = loop && loop->events();
    jrs::Diagnostics stats;
    for (int cycle = 0; cycle < clock.cycles; ++cycle) {
        const double end = (cycle + 1.) * clock.Period;
        int index = 0;
        while (fixed ? index < clock.tmstps : clock.tstart < end) {
            const double remain = end - clock.tstart;
            double cap = opt.cfl * getMinDtGlobal(plan.data(), int(vessels.size()));
            for (auto &b : terminals)
                cap = std::min(cap, b.limit());
            const double target =
                fixed && index + 1 < clock.tmstps ? cycle * clock.Period + (index + 1) * requested : end;
            double dt = fixed ? (events ? target - clock.tstart : requested) : std::min(remain, .98 * cap);
            if (events)
                dt = loop->eventStep(clock.tstart, dt);
            if (fixed && !coupled && dt > cap * (1. + 1e-12))
                throw std::runtime_error("fixed shock dt exceeds stability limit");
            Options method = opt;
            TrialCheck beforePublish;
            if (events)
                beforePublish = [&](Artery *v, U a, U b) {
                    loop->checkPorts(v, a, b, clock.tstart, dt, opt.implicitFV);
                };
            int refinements = 0;
            for (int attempt = 0;;) {
                if (!(dt > 0 && std::isfinite(dt) && clock.tstart + dt > clock.tstart))
                    throw std::runtime_error("unrepresentable shock step");
                auto pending = stats;
                auto pendingSplits = splits;
                nodeRows.clear();
                double splitTime = firstSplit;
                try {
                    if (coupled) {
                        size_t macro = fixed ? cycle * clock.tmstps + index + 1 : clock.step + 1;
                        auto nodes = [&](double stageTime, double weight, bool final) {
                            jrs::Diagnostics scratch;
                            junctions.advance(weight, final ? pending : scratch, stageTime, nullptr,
                                              opt.lossy         ? lossySplit
                                              : opt.causalSplit ? causalSplit
                                                                : nullptr,
                                              final ? &pendingSplits : nullptr,
                                              final && checkNodes ? &nodeRows : nullptr, checkNodes, true);
                            if (final && pendingSplits && splitTime < 0.)
                                splitTime = stageTime;
                        };
                        auto ports = [&](int stage, double weight) {
                            for (auto &b : terminals)
                                b.net =
                                    (stage ? b.net : 0.) + weight * (b.start ? -b.v->Q0Star : b.v->QMStar);
                        };
                        if (opt.gauss)
                            GaussStep::advance(*coupled, *loop, vessels, clock.tstart, dt, macro, nodes,
                                               ports, beforePublish);
                        else
                            coupled->advance(
                                vessels, clock.tstart, dt, macro, opt,
                                [&](bool final) {
                                    nodes(clock.tstart + .5 * dt, dt, final);
                                    loop->midpoint(clock.tstart, dt, final);
                                    if (final)
                                        ports(0, dt);
                                },
                                beforePublish);
                    } else
                        advance(
                            vessels, method, dt,
                            [&](int stage, double fraction, double weight) {
                                junctions.advance(weight, pending, clock.tstart + dt * fraction, nullptr,
                                                  opt.lossy         ? lossySplit
                                                  : opt.causalSplit ? causalSplit
                                                                    : nullptr,
                                                  &pendingSplits, checkNodes ? &nodeRows : nullptr,
                                                  checkNodes);
                                if (pendingSplits && splitTime < 0.)
                                    splitTime = clock.tstart + dt * fraction;
                                if (loop)
                                    loop->trial(stage, clock.tstart, dt);
                                for (auto &b : terminals) {
                                    double prev = stage ? b.net : 0.;
                                    b.solve(stage, fraction, dt, clock.tstart, clock.Period, opt.cfl);
                                    if (method.fourth)
                                        b.net = prev + weight * (b.start ? -b.v->Q0Star : b.v->QMStar);
                                }
                            },
                            tracer ? &*tracer : nullptr, &entropy, beforePublish);
                    splits = pendingSplits;
                    firstSplit = splitTime;
                    stats = pending;
                    if (method.space != opt.space)
                        ++firstOrder;
                    break;
                } catch (const ValveCrossing &event) {
                    if (++refinements > 50)
                        throw std::runtime_error("valve event refinement exhausted");
                    dt = event.step;
                    ++retries;
                } catch (const Retry &e) {
                    if (fixed || attempt++ >= 20)
                        throw;
                    dt = .97 * std::min(dt, e.limit);
                    ++retries;
                } catch (const std::domain_error &) {
                    if (method.fourth && !method.adaptive) {
                        method.fourth = false;
                        ++retries;
                        continue;
                    }
                    if (fixed || attempt >= 20)
                        throw;
                    if (attempt >= 2 && !method.adaptive) {
                        method.space = Space::constant;
                        method.ader = false;
                    }
                    dt *= .5;
                    ++attempt;
                    ++retries;
                }
            }
            if (loop)
                loop->commit(clock.tstart, dt, volume(vessels));
            if (opt.cellLedger)
                for (const auto &x : entropy.ledger) {
                    cellLog << clock.step + 1 << ',' << x.vessel << ',' << x.index << ',' << dt << ',' << x.dx
                            << ',' << x.area << ',' << x.before << ',' << x.after << ',' << x.left << ','
                            << x.right << ',' << x.thetaLeft << ',' << x.thetaRight << ',' << x.drag << ','
                            << x.discharge;
                    if (opt.smoothEntropy)
                        cellLog << ',' << x.correctionL << ',' << x.correctionR;
                    if (opt.fourth)
                        cellLog << ',' << x.integrated << ',' << x.viscosity;
                    cellLog << '\n';
                }
            for (std::size_t k = 0; k < nodeRows.size(); ++k) {
                const auto &x = nodeRows[k];
                const int stages = coupled ? (opt.gauss ? 2 : 1)
                                           : (method.fourth && nodeRows.front().weight < .25 * dt ? 4 : 2);
                nodeLog << clock.step + 1 << ',' << k * stages / nodeRows.size() << ',' << x.time << ','
                        << x.weight << ',' << x.node << ',' << x.vessel << ',' << x.split << ',' << x.q << ','
                        << x.referenceArea << ',' << x.head << ',' << x.common << ',' << x.drop << ','
                        << x.power << ',' << x.constraint << ',' << x.coefficient << ',' << x.angle << ','
                        << x.fraction;
                if (calibrated)
                    nodeLog << ',' << x.effectiveRe << ','
                            << (asymmetric ? (x.effectiveRe >= reLo && x.effectiveRe <= reHi)
                                           : (x.effectiveRe >= 2.929 && x.effectiveRe <= 14.591));
                nodeLog << '\n';
            }
            for (auto &b : terminals) {
                outward += b.net;
                if (b.hasWK()) {
                    double old = b.pc;
                    if (b.kind == "wk3_sdirk2") {
                        const auto &z = b.second;
                        b.pc = z.next;
                        const auto &x = z.stage[0], &y = z.stage[1];
                        maxWorkResidual =
                            std::max(maxWorkResidual, std::abs(z.work - z.loss - z.energyChange));
                        stageLog << clock.tstart + dt << ',' << (&b - terminals.data()) << ',' << dt << ','
                                 << old << ',' << x.pc << ',' << y.pc << ',' << b.pc << ',' << x.pressure
                                 << ',' << x.trace.q << ',' << y.pressure << ',' << y.trace.q << ',' << z.work
                                 << ',' << z.loss << ',' << z.energyChange << '\n';
                    } else if (b.kind == "wk3_implicit") {
                        b.pc = b.wk.back().pc;
                        for (int j = 0; j < 2; ++j) {
                            const auto &x = b.wk[j];
                            maxWorkResidual =
                                std::max(maxWorkResidual, std::abs(x.work - x.dissipation - x.energyChange));
                            wkLog << clock.tstart + (j + 1) * .5 * dt << ',' << (&b - terminals.data()) << ','
                                  << j << ',' << .5 * dt << ',' << x.pressure << ',' << x.trace.q << ','
                                  << x.oldPc << ',' << x.pc << ',' << x.distalFlow << ',' << x.work << ','
                                  << x.dissipation << ',' << x.energyChange << ',' << x.pressureResidual
                                  << '\n';
                        }
                    } else
                        b.pc += b.change;
                    maxWK = std::max(maxWK, std::abs(b.cc * (b.pc - old) - b.net + b.drained));
                    // Use the two accepted stages; a rejected CFL trial never
                    // enters the slow state or the beat ledger.
                    if (b.controller && b.controller->observe(clock.tstart, clock.tstart + dt,
                                                               b.net / dt, b.meanPressure)) {
                        const auto &beat = b.controller->beat();
                        if (beat.updated) {
                            b.r2 = b.referenceR2 * beat.resistanceRatio();
                            if (!(b.r2 > 0 && std::isfinite(b.r2)))
                                throw std::runtime_error("invalid regulated WK3 resistance");
                        }
                        regulation::writeBeat(regulationLog, b.outletId, *b.controller, b.r1 + b.r2,
                                              b.r1 + b.referenceR2);
                    }
                }
            }
            clock.dt = dt;
            ++clock.step;
            if (fixed && events && dt < target - clock.tstart) {
                clock.tstart += dt;
            } else if (fixed) {
                // Count fixed steps exactly, avoiding a final roundoff-sized load update.
                ++index;
                clock.tstart = index == clock.tmstps ? end : cycle * clock.Period + index * requested;
            } else
                clock.tstart =
                    remain - dt <= 8 * std::numeric_limits<double>::epsilon() * end ? end : clock.tstart + dt;
            audit();
            tracker.sample(clock.step, clock.tstart);
            fronts.sample(clock.step, clock.tstart);
            maxResidual = std::max(maxResidual, std::abs(volume(vessels) - initial + outward));
            if (tracer)
                maxTracerError = std::max(
                    maxTracerError, std::abs(tracer->inventory(vessels) - initialTracer + tracer->outward));
            if (cycle >= clock.outputCycles && (clock.step % clock.outputNstep == 0 || clock.tstart == end))
                output.sample(vessels, clock);
        }
    }
    output.finish();
    if (regulationLog.is_open()) regulationLog.close();
    tracker.close();
    fronts.close();
    if (coupled)
        coupled->close();
    if (loop)
        loop->close();
    if (opt.transcritical &&
        std::any_of(vessels.begin(), vessels.end(), [](const auto *v) { return v->locatedFace >= 0; })) {
        std::ofstream file(dir / "shock_locations.csv");
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file << std::setprecision(17) << "vessel,is_jump,root_m,face,face_m,face_residual\n";
        for (std::size_t k = 0; k < vessels.size(); ++k) {
            auto &v = *vessels[k];
            if (v.locatedFace >= 0)
                file << k << ',' << v.locatedJump << ',' << v.locatedX << ',' << v.locatedFace << ','
                     << v.locatedFace * v.dx << ',' << v.locationResidual << '\n';
        }
        file.close();
        if (std::any_of(vessels.begin(), vessels.end(), [](const auto *v) { return v->cutIndex >= 0; })) {
            std::ofstream cut(dir / "shock_subcell.csv");
            cut.exceptions(std::ios::failbit | std::ios::badbit);
            cut << std::setprecision(17)
                << "vessel,j,x_m,fast_fraction,A_fast,A_slow,A_mean,head_residual_Pa,is_jump\n";
            for (std::size_t k = 0; k < vessels.size(); ++k) {
                auto &v = *vessels[k];
                if (v.cutIndex >= 0)
                    cut << k << ',' << v.cutIndex << ',' << v.locatedX << ',' << v.cutFraction << ','
                        << v.cutUp << ',' << v.cutDown << ',' << v.steadyArea[v.cutIndex] << ',' << v.cutError
                        << ',' << v.locatedJump << '\n';
            }
            cut.close();
        }
    }
    if (opt.cellLedger)
        cellLog.close();
    if (opt.cellEntropy) {
        std::ofstream meta(dir / "cell_summary.csv");
        meta.exceptions(std::ios::failbit | std::ios::badbit);
        meta << std::setprecision(17) << "checks,max_defect_J,limited_faces,min_theta\n"
             << entropy.checks << ',' << entropy.cellDefect << ',' << entropy.limited << ','
             << entropy.minTheta << '\n';
        meta.close();
    }
    if (implicit)
        wkLog.close();
    if (sdirk)
        stageLog.close();
    if (checkNodes)
        nodeLog.close();
    if (implicit || opt.causalSplit || opt.entropyBlend || opt.frictionBalance || sdirk || checkNodes ||
        opt.transcritical) {
        std::ofstream extra(dir / "shock_advanced.csv");
        extra.exceptions(std::ios::failbit | std::ios::badbit);
        const bool extended = sdirk || checkNodes || opt.transcritical;
        extra << std::setprecision(17)
              << "min_theta,limited,entropy_supply,max_entropy_defect,causal_splits,first_split,shocks,fans,"
                 "max_index,max_wk_energy_residual";
        if (extended)
            extra << ",network_supply_J,max_network_defect_J,friction_loss_J,node_loss_J,constraint_J";
        extra << '\n'
              << entropy.minTheta << ',' << entropy.limited << ',' << entropy.supply << ','
              << entropy.maxDefect << ',' << splits << ',' << firstSplit << ',' << stats.shocks << ','
              << stats.fans << ',' << stats.maxIndex << ',' << maxWorkResidual;
        if (extended)
            extra << ',' << entropy.networkSupply << ',' << entropy.networkDefect << ','
                  << entropy.frictionLoss << ',' << stats.dissipatedWork << ',' << stats.constraintWork;
        extra << '\n';
        extra.close();
    }
    std::ofstream cells(dir / "shock_cells.csv"), info(dir / "shock_summary.csv");
    for (auto *file : {&cells, &info}) {
        file->exceptions(std::ios::failbit | std::ios::badbit);
        *file << std::setprecision(17);
    }
    cells << "vessel,j,x,A,Q,P,c" << (tracer ? ",phi" : "") << '\n';
    for (std::size_t k = 0; k < vessels.size(); ++k) {
        auto *v = vessels[k];
        for (int j = 0; j < v->M; ++j) {
            cells << k << ',' << j << ',' << v->x0[j] << ',' << v->Aold[j] << ',' << v->Qold[j] << ','
                  << v->P[j] << ',' << v->c[j];
            if (tracer)
                cells << ',' << tracer->segments[k].amount[j] / v->Aold[j];
            cells << '\n';
        }
    }
    info << "time,steps,retries,low_order_steps,min_A,volume0,volume,outward_volume,max_mass_error,max_WK_"
            "error,junction_solves,max_junction_error,sonic,incident,supercritical,max_tracer_error\n"
         << clock.tstart << ',' << clock.step << ',' << retries << ',' << firstOrder << ',' << minA << ','
         << initial << ',' << volume(vessels) << ',' << outward << ',' << maxResidual << ',' << maxWK << ','
         << stats.solves << ',' << stats.maxImbalance << ',' << stats.sonic << ',' << stats.incident << ','
         << stats.supercritical << ',' << maxTracerError << '\n';
    cells.close();
    info.close();
    files.publish();
    std::cout << "Completed " << clock.step << " shock steps at t=" << clock.tstart << ", retries=" << retries
              << ", max volume residual=" << maxResidual << '\n';
    return 0;
#endif
}
} // namespace eon::cardio1d::shockfv
