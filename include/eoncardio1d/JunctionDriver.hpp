#pragma once
#include "ArteryNode.h"
#include "ConfigValue.h"
#include "JunctionRiemann.hpp"
#include "CuffWindow.hpp"
#include <numbers>

namespace eon::cardio1d::jrs {
struct NodeFlux {
    std::size_t node, vessel;
    bool split;
    double time, weight, q, referenceArea, head, common, drop, power, constraint;
    double coefficient, angle, fraction;
    double effectiveRe = 0.;
};
// Install after specialized valve and stenosis registration. COUPLED marks
// reserved nodes so that no legacy total-head solve or correction can overwrite
// a sonic or discontinuous trace. This driver has no accepted-state history.
class Driver {
    struct EndPoint {
        Artery *v;
        bool start;
        double loss;
        std::size_t vessel;
        double angle = 0., fraction = 0.;
    };
    struct Node {
        std::size_t id;
        std::vector<EndPoint> ends;
        double expansion;
        double velocityScale = 0.;
        std::array<double, 5> fit{};
        bool asymmetric = false;
        double viscosity = 0.;
    };
    std::vector<Node> jobs;
    static std::array<double, 3> direction(const YAML::Node &d) {
        if (!d || !d.IsSequence() || d.size() != 3)
            throw std::invalid_argument("geometry_split needs axis or branchAngleDeg");
        std::array<double, 3> vec{d[0].as<double>(), d[1].as<double>(), d[2].as<double>()};
        const double length = std::hypot(vec[0], vec[1], vec[2]);
        if (!(length > 0. && std::isfinite(length)))
            throw std::invalid_argument("invalid junction axis");
        for (double &x : vec)
            x /= length;
        return vec;
    }
    // Velocity-vector mismatch at the design split. Resolve K in the
    // daughter's velocity convention used by the existing junction solver.
    static void geometry(Node &job, const YAML::Node &cfg) {
        auto &legs = job.ends;
        if (legs[0].start || !std::all_of(legs.begin() + 1, legs.end(), [](auto &e) { return e.start; }))
            throw std::invalid_argument("geometry_split requires one parent per branch node");
        const double exponent = cfg["solver"]["splitExponent"].as<double>(3.);
        if (!(exponent > 0. && exponent <= 6.))
            throw std::invalid_argument("invalid splitExponent");
        const auto &p = legs.front();
        const double a = p.v->A0Interface.back();
        double sum = 0.;
        for (std::size_t i = 1; i < legs.size(); ++i) {
            auto &leg = legs[i];
            auto data = cfg["network"][leg.vessel - 1];
            if (data["loss_proximal"])
                throw std::invalid_argument("geometry_split conflicts with loss_proximal");
            if (data["branchAngleDeg"])
                leg.angle = data["branchAngleDeg"].as<double>();
            else {
                auto u = direction(cfg["network"][p.vessel - 1]["axis"]);
                auto v = direction(data["axis"]);
                leg.angle = 180. / std::numbers::pi *
                            std::acos(std::clamp(u[0] * v[0] + u[1] * v[1] + u[2] * v[2], -1., 1.));
            }
            if (!(leg.angle >= 0. && leg.angle <= 180.))
                throw std::invalid_argument("invalid branchAngleDeg");
            leg.fraction = std::pow(leg.v->A0Interface.front() / a, .5 * exponent);
            sum += leg.fraction;
        }
        for (std::size_t i = 1; i < legs.size(); ++i) {
            auto &leg = legs[i];
            leg.fraction /= sum;
            const double r = leg.v->A0Interface.front() / (a * leg.fraction);
            leg.loss =
                (1. - r) * (1. - r) + 4. * r * std::pow(std::sin(leg.angle * std::numbers::pi / 360.), 2);
            if (!(leg.fraction > 0 && std::isfinite(leg.loss)))
                throw std::invalid_argument("invalid branch geometry");
        }
    }

  public:
    Driver(const YAML::Node &cfg, const std::vector<Artery *> &vessels, std::vector<NetNode> &nodes) {
        const auto solver = cfg["solver"];
        const bool all = configValue(solver, "junctionRiemann", false, "solver");
        const double expansion = configValue(solver, "junctionExpansion", 0., "solver");
        if (!(expansion >= 0. && std::isfinite(expansion)))
            throw std::invalid_argument("invalid junctionExpansion multiplier");
        for (std::size_t k = 0; k < nodes.size(); ++k) {
            auto &n = nodes[k];
            if (n.nodeType == NodeBase::INLET || n.nodeType == NodeBase::OUTLET ||
                n.boundaryType == NodeBase::STENOSIS || n.boundaryType == NodeBase::COUPLED)
                continue;
            Node job{k + 1, {}, expansion};
            bool enabled = all || n.nodeType == NodeBase::CONFLUENCE;
            auto add = [&](int id, bool start) {
                auto *v = vessels.at(id);
                const double loss =
                    configValue(cfg["network"][id], start ? "loss_proximal" : "loss_distal", 0., v->name);
                if (!(loss >= 0. && std::isfinite(loss)))
                    throw std::invalid_argument("invalid junction loss");
                enabled = enabled || v->isCuff() || loss > 0. || expansion > 0.;
                job.ends.push_back({v, start, loss, std::size_t(id) + 1});
            };
            for (int id : n.fatherArteries)
                add(id, false);
            for (int id : n.daughterArteries)
                add(id, true);
            if (!enabled)
                continue;
#ifdef USE_TRANSPORT
            throw std::invalid_argument("JRS does not resolve scalar transport");
#endif
            if (job.ends.size() < 2 || job.ends.size() > 4)
                throw std::invalid_argument("JRS: unsupported degree");
            if (job.ends.size() >= 3 && solver) {
                const auto mode = solver["shockJunction"].as<std::string>("");
                job.asymmetric = mode == "asymmetric_split";
                const bool fitted = job.asymmetric || mode == "calibrated_split";
                if (mode == "geometry_split" || mode == "flow_split" || fitted)
                    geometry(job, cfg);
                if (mode == "flow_split" || fitted) {
                    job.velocityScale = solver["lossVelocity"].as<double>(fitted ? 1.e-4 : .1);
                    if (!(job.velocityScale > 0. && std::isfinite(job.velocityScale)))
                        throw std::invalid_argument("flow_split requires positive lossVelocity");
                }
                if (fitted) {
                    const auto fit = solver["lossFit"];
                    const size_t count = job.asymmetric ? 5 : 3;
                    if (job.ends.size() != 3 || !fit || !fit.IsSequence() || fit.size() != count)
                        throw std::invalid_argument(
                            "fitted junction requires a bifurcation and matching lossFit coefficients");
                    for (size_t i = 0; i < count; i++) {
                        job.fit[i] = fit[i].as<double>();
                        if (!(job.fit[i] >= 0. && std::isfinite(job.fit[i])))
                            throw std::invalid_argument("invalid lossFit coefficient");
                    }
                    job.viscosity = cfg["blood"]["mu"].as<double>();
                    if (!(job.viscosity > 0. && std::isfinite(job.viscosity)))
                        throw std::invalid_argument("calibrated_split requires positive viscosity");
                    for (size_t j = 1; j < 3; j++) {
                        double ratio =
                            std::sqrt(job.ends[j].v->A0Interface.front() / job.ends[0].v->A0Interface.back());
                        if (job.asymmetric) {
                            if (job.ends[j].angle < 25. - 1.e-9 || job.ends[j].angle > 75. + 1.e-9 ||
                                ratio < .66 - 1.e-9 || ratio > .89 + 1.e-9)
                                throw std::invalid_argument("asymmetric_split outside geometry range");
                        } else if (job.ends[j].angle < 35. - 1.e-9 || job.ends[j].angle > 90. + 1.e-9 ||
                                   ratio < .8 - 1.e-9 || ratio > .9 + 1.e-9)
                            throw std::invalid_argument("calibrated_split outside geometry range");
                    }
                }
            }
            for (const auto &e : job.ends)
                if (e.v->visco)
                    throw std::invalid_argument("JRS requires elastic segments");
            jobs.push_back(std::move(job));
            n.boundaryType = NodeBase::COUPLED;
        }
    }
    bool enabled() const { return !jobs.empty(); }
    using Split = std::optional<Solution> (*)(std::span<const Ray>);
    void advance(double dt, Diagnostics &stats, double midpoint = 0., CuffWindow *window = nullptr,
                 Split split = nullptr, std::size_t *transmitted = nullptr,
                 std::vector<NodeFlux> *log = nullptr, bool passive = false, bool implicit = false) const {
        if (window)
            window->nodes.resize(jobs.size());
        for (std::size_t i = 0; i < jobs.size(); ++i) {
            const auto &job = jobs[i];
            try {
                std::array<Ray, 4> rays{};
                const auto n = job.ends.size();
                for (std::size_t j = 0; j < n; ++j) {
                    const auto &[v, start, loss, vessel, angle, fraction] = job.ends[j];
                    const int k = start ? 0 : v->M - 1, f = start ? 0 : v->M;
                    const double a = start ? v->cellAl_hat[k] : v->cellAr_hat[k];
                    const double q = start ? v->cellQl_hat[k] : -v->cellQr_hat[k];
                    const auto law = v->isCuff() ? Law::cuff : v->isVein() ? Law::vein : Law::artery;
                    rays[j] = {{law, v->A0Interface[f], v->betaInterface[f], v->rho,
                                v->Pext[k] + (v->isVein() ? 0. : v->Pdiastole), v->cuff},
                               a,
                               q / a,
                               start ? v->R_proximal : v->R_distal,
                               loss};
                    rays[j].splitWeight = job.ends[j].fraction;
                }
                // Borda-Carnot expansion loss. Freeze the two interior areas
                // during the Riemann solve; charge the small side only on inflow.
                if (n == 2 && job.expansion > 0.) {
                    const int small = rays[0].area < rays[1].area ? 0 : 1;
                    rays[small].inflowLoss =
                        job.expansion * std::pow(1. - rays[small].area / rays[1 - small].area, 2);
                }
                const std::span<const Ray> input{rays.data(), n};
                auto candidate = split ? split(input) : std::nullopt;
                auto result = candidate ? *candidate : solve(input);
                if (job.velocityScale > 0.) {
                    // Resolve K and the signed discharges at the same RK stage.
                    // Evaluate velocity mismatch on the solved traces. Convert
                    // K to the frozen-area convention of the inner wave solver.
                    const double eps2 = job.velocityScale * job.velocityScale;
                    std::array<double, 4> target{};
                    for (int it = 0;; ++it) {
                        const double up = -result.face[0].velocity;
                        double error = 0.;
                        for (std::size_t j = 1; j < n; ++j) {
                            const double u = result.face[j].velocity;
                            const double angle = job.ends[j].angle * std::numbers::pi / 180.;
                            const double parallel = u - up * std::cos(angle), normal = up * std::sin(angle);
                            double ratio = rays[j].area / result.face[j].area;
                            target[j] = ratio * ratio *
                                        (parallel * parallel + normal * normal + eps2 * job.ends[j].loss) /
                                        (u * u + eps2);
                            if (job.asymmetric) {
                                const double diameter = 2. * std::sqrt(rays[0].tube.a0 / std::numbers::pi);
                                const double re =
                                    rays[0].tube.rho * diameter * std::sqrt(up * up + eps2) / job.viscosity;
                                const double invRadius = std::sqrt(rays[0].tube.a0 / rays[j].tube.a0);
                                const auto &b = job.fit;
                                target[j] = b[1] * target[j] +
                                            ratio * ratio *
                                                (b[0] + b[2] * up * up / (u * u + eps2) +
                                                 b[3] * (invRadius - 1) * (invRadius - 1) + b[4] * 800. / re);
                            } else if (job.viscosity > 0.) {
                                // The fitted core spans two parent radii on EACH leg.
                                // Use nominal diameters as in the rigid CFD geometries.
                                const double radius = std::sqrt(rays[j].tube.a0 / rays[0].tube.a0);
                                const double diameter = 2. * std::sqrt(rays[j].tube.a0 / std::numbers::pi);
                                const double re =
                                    rays[j].tube.rho * diameter * std::sqrt(u * u + eps2) / job.viscosity;
                                const auto &b = job.fit;
                                target[j] += ratio * ratio *
                                             (b[0] + b[1] * std::cos(angle) + b[2] * (radius - .75)) / re;
                            }
                            if (!std::isfinite(target[j]))
                                throw std::domain_error("invalid flow-dependent K");
                            error = std::max(error, std::abs(target[j] - rays[j].loss) /
                                                        (ratio * ratio + target[j]));
                        }
                        if (error < 1.e-11)
                            break;
                        if (it >= 79)
                            throw std::domain_error("flow-dependent junction did not converge");
                        for (std::size_t j = 1; j < n; ++j)
                            rays[j].loss = std::lerp(rays[j].loss, target[j], candidate ? 1. : .75);
                        candidate = split ? split(input) : std::nullopt;
                        result = candidate ? *candidate : solve(input);
                    }
                }
                if (passive || log) {
                    long double net = 0., scale = 0.;
                    for (std::size_t j = 0; j < n; ++j) {
                        const auto &r = rays[j];
                        const auto &x = result.face[j];
                        const double head =
                            r.tube.pressure(x.area) + .5 * r.tube.rho * x.velocity * x.velocity;
                        const double loss = r.loss + (x.q < 0 ? r.inflowLoss : 0.);
                        const double dp =
                            (r.resistance + .5 * r.tube.rho * loss * std::abs(x.q) / (r.area * r.area)) * x.q;
                        const double constraint = (x.wave == Wave::incident || x.wave == Wave::sonic)
                                                      ? (result.head - head - dp) * x.q
                                                      : 0.;
                        net += head * x.q;
                        scale += std::abs(head * x.q);
                        if (log) {
                            const bool actual = job.velocityScale > 0.;
                            const double ratio = actual ? x.area / r.area : 1.;
                            log->push_back({job.id, job.ends[j].vessel, bool(candidate), midpoint, dt, x.q,
                                            actual ? x.area : r.area, head, result.head, dp, dp * x.q,
                                            constraint, loss * ratio * ratio, job.ends[j].angle,
                                            r.splitWeight});
                            if (job.asymmetric) {
                                const auto &p = rays[0].tube;
                                log->back().effectiveRe =
                                    p.rho * 2. * std::sqrt(p.a0 / std::numbers::pi) *
                                    std::hypot(result.face[0].velocity, job.velocityScale) / job.viscosity;
                            } else if (job.viscosity > 0. && j > 0) {
                                const double diameter = 2. * std::sqrt(r.tube.a0 / std::numbers::pi);
                                log->back().effectiveRe = r.tube.rho * diameter *
                                                          std::hypot(x.velocity, job.velocityScale) /
                                                          job.viscosity;
                            }
                        }
                    }
                    if (passive && (!std::isfinite(net) || net > 1.e-10 + 1.e-10 * scale))
                        throw std::domain_error("junction creates mechanical energy");
                }
                if (candidate && transmitted)
                    ++*transmitted;
                auto *node = window ? &window->nodes[i] : nullptr;
                if (node) {
                    node->id = job.id;
                    node->degree = n;
                    node->lastMidpoint = midpoint;
                    node->lastHeadPa = result.head;
                }
                const auto countNode = [&](Diagnostics &d) {
                    ++d.solves;
                    d.maxImbalance = std::max(d.maxImbalance, std::abs(result.imbalance));
                    d.dissipatedWork += dt * result.dissipatedPower;
                    d.constraintWork += dt * result.constraintPower;
                };
                countNode(stats);
                if (node)
                    countNode(node->stats);
                for (std::size_t j = 0; j < n; ++j) {
                    const auto &[v, start, loss, vessel, angle, fraction] = job.ends[j];
                    const auto &x = result.face[j];
                    if (!implicit && dt * (std::abs(x.velocity) + x.speed) > v->dx * (1. + 1e-12))
                        throw std::runtime_error("face CFL exceeded, reduce time step");
                    const double index = std::abs(x.index());
                    const double initial = rays[j].velocity / rays[j].tube.c(rays[j].area);
                    const auto countFace = [&](Diagnostics &d) {
                        d.twoIncoming += initial < -1.;
                        d.twoOutgoing += initial > 1.;
                        d.shocks += x.wave == Wave::shock;
                        d.fans += x.wave == Wave::rarefaction;
                        d.sonic += x.wave == Wave::sonic;
                        d.incident += x.wave == Wave::incident;
                        d.supercritical += index > 1. + 1e-9;
                        d.maxIndex = std::max(d.maxIndex, index);
                    };
                    countFace(stats);
                    if (node) {
                        countFace(node->stats);
                        if (x.wave == Wave::shock) {
                            const auto &r = rays[j];
                            const double jump = r.tube.pressure(x.area) - r.tube.pressure(r.area);
                            if (jump > node->peakPa) {
                                node->peakPa = jump;
                                node->peakTime = midpoint;
                                node->peakVessel = vessel;
                                node->peakAtStart = start;
                                node->peakSpeed = x.waveSpeed;
                            }
                        }
                    }
                    if (start) {
                        v->A0Star = x.area;
                        v->Q0Star = x.q;
                    } else {
                        v->AMStar = x.area;
                        v->QMStar = -x.q;
                    }
                }
            } catch (const std::exception &e) {
                throw std::runtime_error("JRS node " + std::to_string(job.id) + ": " + e.what());
            }
        }
    }
};
} // namespace eon::cardio1d::jrs
