#pragma once
#include "ShockImplicit.hpp"
#include "ShockCirculation.hpp"

namespace eon::cardio1d::shockfv {
// Two-stage Gauss collocation. A stage contains all FV means, compartment
// volumes and link momenta (algebraic links have zero dummy derivative).
// Junctions and ports are eliminated at each evaluation of that same stage.
class GaussStep {
  public:
    static void advance(ImplicitStep &out, Circulation &c, const std::vector<Artery *> &vessels, double t,
                        double dt, size_t macro, const std::function<void(double, double, bool)> &nodes,
                        const std::function<void(int, double)> &ports, const TrialCheck &check) {
        constexpr double g = Circulation::offset;
        constexpr double a[2][2] = {{.25, .25 - g}, {.25 + g, .25}};
        c.gaussMode = true;
        Vector old, unit, inv;
        std::vector<Law> laws;
        std::vector<U> begin;
        for (auto v : vessels)
            for (int i = 0; i < v->M; i++) {
                auto &m = laws.emplace_back(
                    Law{v->A0[i], v->beta[i], v->Pext[i] + v->Pdiastole, v->rho, v->isVein()});
                U u{v->Aold[i], v->Qold[i]};
                begin.push_back(u);
                old.insert(old.end(), {u.a, u.q});
                unit.insert(unit.end(), {m.a0, m.a0 * m.c(m.a0)});
                double d = 1 + .25 * dt * m.radius(u) / v->dx;
                inv.insert(inv.end(), {1. / d, 1. / (d - .25 * dt * v->Cf / u.a)});
            }
        const size_t V = old.size(), F = V + c.vol.size();
        old.insert(old.end(), c.vol.begin(), c.vol.end());
        old.insert(old.end(), c.flow.begin(), c.flow.end());
        const size_t n = old.size();
        // During event location extend the active branch smoothly. Crossing
        // trials are discarded by finish(), so a Newton perturbation cannot
        // change the valve law before the localized event.
        std::vector<bool> open;
        for (auto &b : c.links) {
            auto initial = [&](size_t i) {
                auto &h = c.chambers[i];
                return h.elastance(t / c.period) * (c.vol[i] - h.v0);
            };
            open.push_back(!b.valve || initial(b.i) > initial(b.j));
        }
        unit.resize(n, 1.e-4);
        inv.resize(n, 1.);
        for (size_t k = 0; k < c.links.size(); k++) {
            auto &b = c.links[k];
            if (b.l > 0)
                inv[F + k] = 1. / (1. + .25 * dt * b.r / b.l);
        }
        Vector x = old, scale = unit, diag = inv, rhs(2 * n);
        x.insert(x.end(), old.begin(), old.end());
        scale.insert(scale.end(), unit.begin(), unit.end());
        diag.insert(diag.end(), inv.begin(), inv.end());
        std::vector<SmoothFV> grid(vessels.size());
        // Impedance is defined at the physical boundary. Using the last
        // centre's static pressure at fixed total head biases tapered ports.
        std::map<Artery *, size_t> index;
        for (size_t j = 0; j < vessels.size(); j++)
            index[vessels[j]] = j;
        for (auto &p : c.ports) {
            auto &z = grid[index.at(p.v)];
            (p.start ? z.inletFace : z.outletFace) = true;
        }
        std::vector<U> u(begin.size());
        std::vector<ImplicitStep::Row> ledger(begin.size());
        double courant = 0.;
        auto evaluate = [&](const Vector &y, bool final = false) {
            courant = 0.;
            for (int j = 0; j < 2; j++) {
                auto Y = std::span(y).subspan(j * n, n);
                auto R = std::span(rhs).subspan(j * n, n);
                double time = t + dt * (.5 + (j ? g : -g));
                for (size_t i = 0; i < u.size(); i++) {
                    u[i] = {Y[2 * i], Y[2 * i + 1]};
                    if (!valid(u[i]))
                        throw std::domain_error("invalid Gauss stage");
                }
                size_t base = 0;
                for (size_t k = 0; k < vessels.size(); k++) {
                    auto v = vessels[k];
                    grid[k].reconstruct(*v, std::span(u).subspan(base, v->M),
                                        std::span(laws).subspan(base, v->M), true, true, false);
                    base += v->M;
                }
                nodes(time, .5 * dt, final);
                auto &s = c.stages[j];
                s.closure = s.residual = 0.;
                s.p.resize(c.vol.size());
                s.rate.assign(c.vol.size(), 0.);
                for (size_t i = 0; i < c.vol.size(); i++) {
                    auto &h = c.chambers[i];
                    if (!(Y[V + i] > 0))
                        throw std::domain_error("invalid Gauss volume");
                    s.p[i] = h.elastance(time / c.period) * (Y[V + i] - h.v0);
                }
                s.flow.resize(c.links.size());
                s.dq.resize(c.links.size());
                for (size_t k = 0; k < c.links.size(); k++) {
                    auto &b = c.links[k];
                    double dp = s.p[b.i] - s.p[b.j];
                    double drop = !b.valve                         ? dp
                                  : c.events() && dt > c.tolerance ? (open[k] ? dp : 0.)
                                                                   : std::max(dp, 0.);
                    double q = b.l > 0 ? Y[F + k] : drop / b.r;
                    s.flow[k] = q;
                    s.rate[b.i] -= q;
                    s.rate[b.j] += q;
                    R[F + k] = s.dq[k] = b.l > 0 ? (dp - b.r * q) / b.l : 0.;
                }
                s.trace.clear();
                for (auto &p : c.ports) {
                    auto &zgrid = grid[index.at(p.v)];
                    p.m = p.start ? zgrid.cells.front().left.m : zgrid.cells.back().right.m;
                    bool blocked = false;
                    auto z = p.response(s.p[p.i], blocked);
                    p.apply(z);
                    s.rate[p.i] += z.outflow;
                    if (!blocked)
                        s.closure = std::max(s.closure, std::abs(z.pressure - s.p[p.i] - p.r * z.outflow));
                    s.trace.push_back(z);
                }
                std::copy(s.rate.begin(), s.rate.end(), R.begin() + V);
                if (final)
                    ports(j, .5 * dt);
                base = 0;
                for (size_t k = 0; k < vessels.size(); k++) {
                    auto v = vessels[k];
                    grid[k].fluxes(*v, std::span(laws).subspan(base, v->M));
                    for (int i = 0; i < v->M; i++, base++) {
                        auto &z = grid[k].cells[i];
                        auto &l = grid[k].faces[i], &r = grid[k].faces[i + 1];
                        courant = std::max(
                            courant, dt / v->dx * std::max({l.speed, r.speed, laws[base].radius(u[base])}));
                        double drag = v->Cf * (z.left.u.u() + 4 * z.mid.u.u() + z.right.u.u()) / 6.;
                        U f = (1. / v->dx) * (l.r - r.l);
                        R[2 * base] = f.a;
                        R[2 * base + 1] = f.q + drag;
                        if (final) {
                            auto &b = ledger[base];
                            if (!j)
                                b = {begin[base], u[base], {}, l.r, r.l, drag};
                            else {
                                b.mid = .5 * (b.mid + u[base]);
                                b.left = .5 * (b.left + l.r);
                                b.right = .5 * (b.right + r.l);
                                b.source = .5 * (b.source + drag);
                            }
                        }
                    }
                }
            }
            Vector r(2 * n);
            for (int j = 0; j < 2; j++)
                for (size_t i = 0; i < n; i++)
                    r[j * n + i] = y[j * n + i] - old[i] - dt * (a[j][0] * rhs[i] + a[j][1] * rhs[n + i]);
            return r;
        };
        KrylovOptions controls;
        controls.relativeDifference = 2.e-7;
        constexpr double tol = 2.e-12;
        auto solution = interfaceNewtonKrylov(
            x, scale, scale, evaluate, [&](const Vector &) { return diag; }, tol, controls);
        auto r = evaluate(solution.nonlinear.x, true);
        double error = 0.;
        for (size_t i = 0; i < r.size(); i++) {
            if (!(std::abs(r[i]) <= tol * scale[i]))
                throw std::domain_error("Gauss residual");
            error = std::max(error, std::abs(r[i]) / scale[i]);
            if (i % n >= V && i % n < F) {
                auto &s = c.stages[i / n];
                s.residual = std::max(s.residual, std::abs(r[i]));
                s.iterations = int(solution.nonlinear.iterations);
            }
        }
        c.finish(t, dt);
        for (size_t i = 0; i < u.size(); i++) {
            u[i] = begin[i] + (.5 * dt) * U{rhs[2 * i] + rhs[n + 2 * i], rhs[2 * i + 1] + rhs[n + 2 * i + 1]};
            if (!valid(u[i]) || !std::isfinite(laws[i].p(u[i].a) + laws[i].radius(u[i])))
                throw std::domain_error("invalid Gauss endpoint");
            ledger[i].next = u[i];
        }
        size_t k = 0;
        if (check)
            for (auto v : vessels) {
                auto m = std::span(laws).subspan(k, v->M);
                auto trace = [&](const std::vector<U> &states, int i, int side) {
                    return SmoothFV::interpolate(std::span(states).subspan(k, v->M), m, i, side, true, true)
                        .u;
                };
                U left = trace(begin, 0, -1), right = trace(begin, v->M - 1, 1);
                v->cellAl_hat.front() = left.a;
                v->cellQl_hat.front() = left.q;
                v->cellAr_hat.back() = right.a;
                v->cellQr_hat.back() = right.q;
                check(v, trace(u, 0, -1), trace(u, v->M - 1, 1));
                k += v->M;
            }
        // Nothing gets published for a rejected event trial.
        out.history << macro << ',' << t + dt << ',' << dt << ',' << solution.nonlinear.iterations << ','
                    << solution.linearIterations << ',' << solution.evaluations + 1 << ',' << error << ','
                    << courant << '\n';
        k = 0;
        for (size_t j = 0; j < vessels.size(); j++) {
            auto v = vessels[j];
            if (out.cells.is_open())
                for (int i = 0; i < v->M; i++) {
                    auto &b = ledger[k + i];
                    out.cells << t + dt << ',' << j << ',' << i << ',' << v->dx;
                    for (auto z : {b.initial, b.mid, b.next, b.left, b.right})
                        out.cells << ',' << z.a << ',' << z.q;
                    out.cells << ',' << b.source << '\n';
                }
            publish(*v, std::span<const U>(u).subspan(k, v->M));
            k += v->M;
        }
    }
};
} // namespace eon::cardio1d::shockfv
