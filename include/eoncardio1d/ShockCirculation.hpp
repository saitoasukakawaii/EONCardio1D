#pragma once
#include "ShockNetwork.hpp"
#include "ShockWindkessel.hpp"
#include "Port.hpp"
#include <numeric>
#include <map>
#include <iomanip>
#include <fstream>
#include <filesystem>

namespace eon::cardio1d::shockfv {
struct ValveCrossing {
    double step;
};
// Passive links + prescribed time-varying elastances. All SI. Positive port
// flux leaves 1D and enters the attached compartment, at either end.
class Circulation {
    friend class GaussStep;
    bool gaussMode = false;
    static constexpr double offset = .28867513459481288225;
    using Vec = std::vector<double>;
    using Index = std::size_t;
    struct Chamber {
        std::string name;
        double v0, emin, emax, phase, duration;
        double elastance(double t) const {
            double x = t - phase;
            x = (x - std::floor(x)) / duration;
            if (x >= 1.)
                return emin;
            double a = std::sin(3.14159265358979323846 * x);
            return emin + (emax - emin) * a * a;
        }
    };
    struct Link {
        Index i, j;
        double r, l;
        bool valve;
    };
    struct Port {
        Index i;
        Artery *v;
        bool start;
        Law m;
        double r;
        bool valve;
        PortSample stopTrace(U z) const {
            const End end = start ? End::inlet : End::outlet;
            auto inv = [&](double a) { return m.venous ? vein::invariant(a, m.a0, m.k, m.rho) : 4 * m.c(a); };
            return solvePort(
                end, Control::outflow, 0., z.a, z.q, m.rho, inv, [&](double a) { return m.c(a); },
                [&](double a) { return m.p(a); }, [&](double p) { return inverse(m, p); });
        }
        PortSample response(double pressure, bool &blocked) const {
            End end = start ? End::inlet : End::outlet;
            U z = start ? U{v->cellAl_hat.front(), v->cellQl_hat.front()}
                        : U{v->cellAr_hat.back(), v->cellQr_hat.back()};
            auto inv = [&](double a) { return m.venous ? vein::invariant(a, m.a0, m.k, m.rho) : 4 * m.c(a); };
            auto speed = [&](double a) { return m.c(a); };
            auto wall = [&](double a) { return m.p(a); };
            blocked = false;
            if (valve) {
                auto stop = stopTrace(z);
                // Valve permits the vessel's positive axial direction only.
                if (axialSign(end) * (stop.pressure - pressure) <= 0.) {
                    blocked = true;
                    return stop;
                }
            }
            return solveImpedancePort(end, pressure, r, z.a, z.q, m.rho, inv, speed, wall);
        }
        void apply(const PortSample &s) const {
            if (start) {
                v->A0Star = s.area;
                v->Q0Star = -s.outflow;
            } else {
                v->AMStar = s.area;
                v->QMStar = s.outflow;
            }
        }
    };
    struct Stage {
        Vec p, rate, flow, dq;
        std::vector<PortSample> trace;
        double residual = 0., closure = 0.;
        int iterations = 0;
    };
    std::vector<Chamber> chambers;
    std::map<std::string, Index> ids;
    std::vector<Link> links;
    std::vector<Port> ports;
    Vec vol, flow, nextVol, nextFlow;
    Stage stages[2];
    double period, initial = 0.;
    std::ofstream log;
    struct Event {
        bool port;
        Index index;
        double left, right;
    };
    std::vector<Event> pending;
    std::ofstream eventLog;
    double tolerance = 0.;
    int samples = 1;
    int subdivisions = 0;
    bool midpointMode = false;
    // Dense screening only. A sign reversal forces a fresh coupled solve.
    // Include activation extrema independently of the uniform probe grid.
    template <class Gap> void screen(bool port, Index k, double t, double dt, Gap gap) {
        const double left = gap(0.);
        if (samples > 1 && dt > tolerance) {
            auto probe = [&](double x) {
                if (x > 0 && x < 1) {
                    const double value = gap(x);
                    if (!std::isfinite(value))
                        throw std::domain_error("invalid dense valve gap");
                    if (subdivisions && (left > 0) != (value > 0)) {
                        double lo = 0., hi = x;
                        for (int j = 0; j < 48 && (hi - lo) * dt > .125 * tolerance; j++) {
                            double mid = .5 * (lo + hi);
                            if ((gap(mid) > 0) == (left > 0))
                                lo = mid;
                            else
                                hi = mid;
                        }
                        throw ValveCrossing{std::max(.5 * tolerance, lo * dt - .25 * tolerance)};
                    }
                    if ((left > 0) != (value > 0))
                        throw ValveCrossing{x * dt};
                }
            };
            for (int j = 1; j < samples; j++)
                probe(double(j) / samples);
            for (const auto &c : chambers)
                if (c.emax > c.emin)
                    for (double z : {0., .5, 1.}) {
                        double phase = c.phase + z * c.duration;
                        double next = (std::floor(t / period - phase) + 1 + phase) * period;
                        if (next > t + 8 * std::numeric_limits<double>::epsilon() * period)
                            probe((next - t) / dt);
                    }
        }
        crossing(port, k, left, gap(1.), dt);
    }
    double densePressure(Index i, double t, double dt, double x) const {
        double v = std::lerp(vol[i], nextVol[i], x);
        if (gaussMode)
            v += dt * x * (x - 1.) * (stages[1].rate[i] - stages[0].rate[i]) / (4. * offset);
        return chambers[i].elastance((t + x * dt) / period) * (v - chambers[i].v0);
    }
    void crossing(bool port, Index i, double left, double right, double dt) {
        if (!std::isfinite(left + right))
            throw std::domain_error("invalid valve pressure gap");
        if ((left > 0.) == (right > 0.))
            return;
        if (dt > tolerance) {
            // Approach the earliest observed zero from the left. Re-solve
            // both stages, never commit an interpolated state.
            const double estimate = dt * (left / (left - right));
            throw ValveCrossing{
                std::clamp(.95 * estimate - .5 * tolerance, .95 * tolerance, .85 * dt + .10 * tolerance)};
        }
        pending.push_back({port, i, left, right});
    }
    Index id(const YAML::Node &node) const {
        auto it = ids.find(node.as<std::string>());
        if (it == ids.end())
            throw std::invalid_argument("unknown circulation chamber");
        return it->second;
    }
    // Residual Jacobian is C + h times a conductance Laplacian with
    // nonnegative port contributions on the diagonal. Dense SPD elimination.
    static Vec solve(Vec a, Vec b) {
        Index n = b.size();
        for (Index i = 0; i < n; ++i) {
            double d = a[i * n + i];
            if (!(d > 0. && std::isfinite(d)))
                throw std::domain_error("singular circulation tangent");
            for (Index j = i + 1; j < n; ++j) {
                double f = a[j * n + i] / d;
                for (Index k = i + 1; k < n; ++k)
                    a[j * n + k] -= f * a[i * n + k];
                b[j] -= f * b[i];
            }
        }
        for (Index i = n; i-- > 0;) {
            for (Index j = i + 1; j < n; ++j)
                b[i] -= a[i * n + j] * b[j];
            b[i] /= a[i * n + i];
        }
        return b;
    }
    Stage implicit(double t, double h, double predictor) const {
        const Index n = vol.size();
        Vec base = vol, q0 = flow, compliance(n), p(n), jac(n * n), rhs(n);
        if (predictor > 0.) {
            for (Index i = 0; i < n; ++i)
                base[i] += predictor * stages[0].rate[i];
            for (Index i = 0; i < links.size(); ++i)
                q0[i] += predictor * stages[0].dq[i];
        }
        for (Index i = 0; i < n; ++i) {
            compliance[i] = 1. / chambers[i].elastance(t / period);
            p[i] = (base[i] - chambers[i].v0) / compliance[i];
        }
        Stage s;
        s.trace.resize(ports.size());
        s.flow.resize(links.size());
        s.dq.resize(links.size());
        auto evaluate = [&](const Vec &x) {
            s.rate.assign(n, 0.);
            s.residual = s.closure = 0.;
            std::fill(jac.begin(), jac.end(), 0.);
            for (Index i = 0; i < n; ++i)
                jac[i * n + i] = compliance[i];
            for (Index k = 0; k < links.size(); ++k) {
                const auto &[i, j, r, l, valve] = links[k];
                const double dp = x[i] - x[j], g = valve && dp <= 0. ? 0. : h / (l + h * r);
                const double q = l > 0. ? (l * q0[k] + h * dp) / (l + h * r) : g * dp;
                s.flow[k] = q;
                s.dq[k] = l > 0. ? (dp - r * q0[k]) / (l + h * r) : 0.;
                s.rate[i] -= q;
                s.rate[j] += q;
                jac[i * n + i] += h * g;
                jac[j * n + j] += h * g;
                jac[i * n + j] -= h * g;
                jac[j * n + i] -= h * g;
            }
            for (Index k = 0; k < ports.size(); ++k) {
                const auto &port = ports[k];
                Index i = port.i;
                bool blocked;
                auto z = port.response(x[i], blocked);
                s.trace[k] = z;
                s.rate[i] += z.outflow;
                if (!blocked) {
                    jac[i * n + i] += h / (port.r - z.dPressureDOutflow);
                    s.closure = std::max(s.closure, std::abs(z.pressure - x[i] - port.r * z.outflow));
                }
            }
            for (Index i = 0; i < n; ++i) {
                double v = chambers[i].v0 + compliance[i] * x[i];
                rhs[i] = base[i] + h * s.rate[i] - v;
                if (!std::isfinite(rhs[i] + x[i]))
                    throw std::domain_error("invalid circulation residual");
                s.residual = std::max(s.residual, std::abs(rhs[i]));
            }
        };
        evaluate(p);
        for (int it = 0; it < 32; ++it) {
            if (s.residual <= 2.e-17) {
                for (Index i = 0; i < n; ++i)
                    if (!(chambers[i].v0 + compliance[i] * p[i] > 0.))
                        throw std::domain_error("nonpositive chamber volume");
                s.p = p;
                s.iterations = it;
                return s;
            }
            const double old = s.residual;
            auto delta = solve(jac, rhs);
            bool accepted = false;
            for (int j = 0; j < 18; ++j) {
                Vec candidate = p;
                for (Index i = 0; i < n; ++i)
                    candidate[i] += std::ldexp(delta[i], -j);
                try {
                    evaluate(candidate);
                } catch (const std::runtime_error &) {
                    continue;
                }
                if (s.residual < old) {
                    p.swap(candidate);
                    accepted = true;
                    break;
                }
            }
            if (!accepted)
                break;
        }
        throw std::domain_error("circulation Newton failed");
    }

  public:
    explicit Circulation(const YAML::Node &cfg) : period(cfg["period"].as<double>()) {
        if (cfg["eventSubdivisions"]) {
            subdivisions = cfg["eventSubdivisions"].as<int>();
            if (subdivisions < 4 || subdivisions > 4096 || !cfg["eventSamples"])
                throw std::invalid_argument("eventSubdivisions requires eventSamples and 4..4096 segments");
        }
        if (cfg["eventSamples"]) {
            samples = cfg["eventSamples"].as<int>();
            if (samples < 2 || samples > 4096 || !cfg["eventTolerance"])
                throw std::invalid_argument("eventSamples requires eventTolerance and 2..4096 samples");
        }
        if (cfg["eventTolerance"]) {
            tolerance = cfg["eventTolerance"].as<double>();
            if (!(tolerance > 0. && tolerance < period && std::isfinite(tolerance)))
                throw std::invalid_argument("eventTolerance must be positive and shorter than the cycle");
        }
        if (!(period > 0. && std::isfinite(period)) || !cfg["chambers"].IsSequence() ||
            !cfg["links"].IsSequence())
            throw std::invalid_argument("invalid circulation definition");
        for (auto c : cfg["chambers"]) {
            auto name = c["name"].as<std::string>();
            double e = c["E"].as<double>(), em = c["Emax"].as<double>(e), v = c["volume"].as<double>(),
                   v0 = c["V0"].as<double>(), phase = c["phase"].as<double>(0.),
                   dur = c["duration"].as<double>(1.);
            if (name.empty() ||
                name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_0123456789") !=
                    std::string::npos ||
                !ids.emplace(name, vol.size()).second ||
                !(v > 0. && v0 >= 0. && e > 0. && em >= e && dur > 0. && dur <= 1. && phase >= 0. &&
                  phase < 1. && std::isfinite(v + v0 + em)))
                throw std::invalid_argument("invalid or duplicate circulation chamber");
            chambers.push_back({name, v0, e, em, phase, dur});
            vol.push_back(v);
        }
        for (auto a : cfg["links"]) {
            Index i = id(a["from"]), j = id(a["to"]);
            double r = a["R"].as<double>(), l = a["L"].as<double>(0.), q = a["Q0"].as<double>(0.);
            bool valve = a["valve"].as<bool>(false);
            if (i == j || !(r > 0. && l >= 0. && std::isfinite(r + l + q)) || (valve && l > 0.) ||
                (l == 0. && a["Q0"]))
                throw std::invalid_argument("invalid circulation link (Q0 needs L, valve needs L=0)");
            links.push_back({i, j, r, l, valve});
            flow.push_back(q);
        }
    }
    void bind(Artery *v, bool start, const Law &m, const YAML::Node &def) {
        auto i = id(def[start ? "proximalChamber" : "distalChamber"]);
        double r = def[start ? "R_proximal" : "R_distal"].as<double>(0.);
        if (!(r >= 0. && std::isfinite(r)))
            throw std::invalid_argument("invalid circulation resistance");
        ports.push_back({i, v, start, m, r, def[start ? "proximalValve" : "distalValve"].as<bool>(false)});
    }
    void open(const YAML::Node &net, const std::filesystem::path &dir, double blood) {
        // Connectivity through both the lumped graph and actual 1D segments.
        std::map<Index, Index> parent;
        auto root = [&](Index i) {
            while (parent.count(i))
                i = parent.at(i);
            return i;
        };
        auto join = [&](Index i, Index j) {
            if (root(i) != root(j))
                parent[root(i)] = root(j);
        };
        for (auto &x : links)
            join(x.i, x.j);
        for (auto v : net) {
            Index a = vol.size() + v["sn"].as<Index>(), b = vol.size() + v["tn"].as<Index>();
            join(a, b);
            if (v["inlet"])
                join(a, id(v["proximalChamber"]));
            if (v["outletType"])
                join(b, id(v["distalChamber"]));
        }
        if (ports.size() < 2 || vol.empty())
            throw std::invalid_argument("circulation requires at least two ports");
        for (Index i = 0; i < vol.size(); ++i)
            if (root(i) != root(0))
                throw std::invalid_argument("disconnected circulation chamber");
        for (auto v : net)
            if (root(vol.size() + v["sn"].as<Index>()) != root(0))
                throw std::invalid_argument("disconnected circulation segment");
        initial = std::accumulate(vol.begin(), vol.end(), blood);
        if (events()) {
            eventLog.exceptions(std::ios::failbit | std::ios::badbit);
            eventLog.open(dir / "shock_events.csv");
            eventLog << std::setprecision(17)
                     << "is_port,index,opens,t_left,t_right,t_root,gap_left_Pa,gap_right_Pa\n";
        }
        log.exceptions(std::ios::failbit | std::ios::badbit);
        log.open(dir / "shock_loop.csv");
        log << std::setprecision(17)
            << "time,dt,stage,stage_time,iterations,residual_m3,closure_Pa,V1D,V0D,total_error";
        for (auto &x : chambers)
            log << ",P_" << x.name << ",V_" << x.name;
        for (Index i = 0; i < links.size(); ++i)
            log << ",link_" << i;
        for (Index i = 0; i < ports.size(); ++i)
            log << ",port_" << i << ",wall_" << i;
        log << '\n';
    }
    static constexpr double gamma = SDIRKLoad::gamma;
    bool events() const { return tolerance > 0.; }
    double eventStep(double t, double dt) const {
        if (!subdivisions)
            return dt;
        // Align activation onsets and resolve short activations even with
        // identical gap signs at the two macro endpoints.
        for (const auto &c : chambers)
            if (c.emax > c.emin) {
                double x = t / period - c.phase;
                x -= std::floor(x);
                double eps = 64 * std::numeric_limits<double>::epsilon() * (1. + std::abs(t / period));
                if (1. - x < eps)
                    x = 0.;
                if (x < c.duration - eps)
                    dt = std::min(dt, period * std::min(c.duration / subdivisions, c.duration - x));
                else
                    dt = std::min(dt, period * (1. - x));
            }
        return dt;
    }
    void checkPorts(Artery *v, U first, U last, double t, double dt, bool reconstructed = false) {
        for (Index k = 0; k < ports.size(); ++k) {
            const auto &b = ports[k];
            if (!b.valve || b.v != v)
                continue;
            const int index = b.start ? 0 : v->M - 1;
            U prev{v->Aold[index], v->Qold[index]};
            if (reconstructed)
                prev = b.start ? U{v->cellAl_hat.front(), v->cellQl_hat.front()}
                               : U{v->cellAr_hat.back(), v->cellQr_hat.back()};
            const double sign = b.start ? -1. : 1.;
            U end = b.start ? first : last;
            screen(true, k, t, dt, [&](double x) {
                U state{std::lerp(prev.a, end.a, x), std::lerp(prev.q, end.q, x)};
                return sign * (b.stopTrace(state).pressure - densePressure(b.i, t, dt, x));
            });
        }
    }
    void trial(int j, double t, double dt) {
        try {
            stages[j] =
                implicit(t + dt * (j ? 1. - gamma : gamma), gamma * dt, j ? dt * (1. - 2. * gamma) : 0.);
        } catch (const std::runtime_error &e) {
            throw std::domain_error(e.what());
        }
        for (Index k = 0; k < ports.size(); ++k)
            ports[k].apply(stages[j].trace[k]);
        if (!j)
            return;
        finish(t, dt);
    }
    void midpoint(double t, double dt, bool final) {
        midpointMode = true;
        stages[0] = implicit(t + .5 * dt, .5 * dt, 0.);
        for (Index k = 0; k < ports.size(); k++)
            ports[k].apply(stages[0].trace[k]);
        if (final) {
            stages[1] = stages[0];
            finish(t, dt);
        }
    }

  private:
    void finish(double t, double dt) {
        nextVol = vol;
        nextFlow = flow;
        for (Index i = 0; i < vol.size(); ++i) {
            nextVol[i] += .5 * dt * (stages[0].rate[i] + stages[1].rate[i]);
            if (!(nextVol[i] > 0. && std::isfinite(nextVol[i])))
                throw std::domain_error("circulation exhausted volume");
        }
        for (Index k = 0; k < links.size(); ++k) {
            nextFlow[k] += .5 * dt * (stages[0].dq[k] + stages[1].dq[k]);
            if (!std::isfinite(nextFlow[k]))
                throw std::domain_error("invalid circulation flow");
        }
        if (events()) {
            pending.clear();
            for (Index k = 0; k < links.size(); ++k) {
                const auto &a = links[k];
                if (!a.valve)
                    continue;
                screen(false, k, t, dt,
                       [&](double x) { return densePressure(a.i, t, dt, x) - densePressure(a.j, t, dt, x); });
            }
        }
    }

  public:
    // Called only after the complete 1D trial, including CFL and entropy checks.
    void commit(double t, double dt, double blood) {
        for (const auto &e : pending) {
            double root = t + dt * e.left / (e.left - e.right);
            eventLog << e.port << ',' << e.index << ',' << (e.right > 0.) << ',' << t << ',' << t + dt << ','
                     << root << ',' << e.left << ',' << e.right << '\n';
        }
        vol.swap(nextVol);
        flow.swap(nextFlow);
        double total = std::accumulate(vol.begin(), vol.end(), 0.);
        for (int j = 0; j < (midpointMode ? 1 : 2); ++j) {
            auto &s = stages[j];
            log << t + dt << ',' << dt << ',' << j << ','
                << t + dt * (midpointMode ? .5
                             : gaussMode  ? .5 + (j ? offset : -offset)
                             : j          ? 1. - gamma
                                          : gamma)
                << ',' << s.iterations << ',' << s.residual << ',' << s.closure << ',' << blood << ','
                << total << ',' << blood + total - initial;
            for (Index i = 0; i < vol.size(); ++i)
                log << ',' << s.p[i] << ',' << vol[i];
            for (auto q : s.flow)
                log << ',' << q;
            for (auto &z : s.trace)
                log << ',' << z.outflow << ',' << z.pressure;
            log << '\n';
        }
    }
    void close() {
        log.close();
        if (events())
            eventLog.close();
    }
};
} // namespace eon::cardio1d::shockfv
