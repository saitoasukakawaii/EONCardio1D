#pragma once
#include "ShockNetwork.hpp"
#include "SmoothFV.hpp"
#include "NewtonKrylov.hpp"
#include <fstream>
#include <filesystem>
#include <iomanip>
namespace eon::cardio1d::shockfv {
// Nonlinear elimination of the closed circulation. Every residual evaluation
// rebuilds the ports, chambers, junctions, Godunov fluxes and viscous source
// at the same unknown midpoint. Only the final evaluation may stage events.
class ImplicitStep {
    friend class GaussStep;
    std::ofstream history, cells;
    struct Row {
        U initial, mid, next, left, right;
        double source;
    };

  public:
    ImplicitStep(const std::filesystem::path &dir, bool detail) {
        history.exceptions(std::ios::badbit | std::ios::failbit);
        history.open(dir / "shock_implicit.csv");
        history << std::setprecision(17)
                << "macro,time,dt,iterations,linear_iterations,evaluations,residual,courant\n";
        if (detail) {
            cells.exceptions(std::ios::badbit | std::ios::failbit);
            cells.open(dir / "shock_implicit_cells.csv");
            cells << std::setprecision(17)
                  << "time,vessel,j,dx,A0,Q0,A_mid,Q_mid,A,Q,left_A,left_Q,right_A,right_Q,source_Q\n";
        }
    }
    void close() {
        history.close();
        if (cells.is_open())
            cells.close();
    }
    void advance(const std::vector<Artery *> &vessels, double t, double dt, size_t macro, const Options &opt,
                 const std::function<void(bool)> &boundaries, const TrialCheck &check) {
        Vector x, scale, diag;
        std::vector<Law> laws;
        for (auto v : vessels)
            for (int i = 0; i < v->M; i++) {
                auto &m = laws.emplace_back(
                    Law{v->A0[i], v->beta[i], v->Pext[i] + v->Pdiastole, v->rho, v->isVein()});
                U u{v->Aold[i], v->Qold[i]};
                x.insert(x.end(), {u.a, u.q});
                scale.insert(scale.end(), {m.a0, m.a0 * m.c(m.a0)});
                const double d = 1 + .5 * dt * m.radius(u) / v->dx;
                diag.insert(diag.end(), {1. / d, 1. / (d - .5 * dt * v->Cf / u.a)});
            }
        std::vector<Row> rows(laws.size());
        std::vector<U> next(laws.size());
        std::vector<SmoothFV> grid(opt.implicitFV ? vessels.size() : 0);
        double courant = 0.;
        auto residual = [&](const Vector &y, bool final = false) {
            Vector r(y.size());
            size_t k = 0;
            courant = 0.;
            for (auto v : vessels)
                for (int i = 0; i < v->M; i++, k++) {
                    U u{y[2 * k], y[2 * k + 1]};
                    if (!valid(u))
                        throw std::domain_error("invalid implicit midpoint");
                    rows[k].mid = u;
                    v->cellAl_hat[i] = v->cellAr_hat[i] = u.a;
                    v->cellQl_hat[i] = v->cellQr_hat[i] = u.q;
                }
            if (opt.implicitFV) {
                size_t base = 0;
                for (size_t j = 0; j < vessels.size(); j++) {
                    auto v = vessels[j];
                    for (int i = 0; i < v->M; i++)
                        next[base + i] = rows[base + i].mid;
                    grid[j].reconstruct(*v, std::span(next).subspan(base, v->M),
                                        std::span(laws).subspan(base, v->M), true, opt.cubicPort);
                    base += v->M;
                }
            }
            boundaries(final);
            k = 0;
            for (size_t j = 0; j < vessels.size(); j++) {
                auto v = vessels[j];
                if (opt.implicitFV)
                    grid[j].fluxes(*v, std::span(laws).subspan(k, v->M));
                auto left =
                    opt.implicitFV ? grid[j].faces.front() : constant({v->A0Star, v->Q0Star}, laws[k]);
                for (int i = 0; i < v->M; i++, k++) {
                    U u = rows[k].mid, old{v->Aold[i], v->Qold[i]};
                    auto right = opt.implicitFV  ? grid[j].faces[i + 1]
                                 : i + 1 == v->M ? constant({v->AMStar, v->QMStar}, laws[k])
                                 : opt.subcriticalInterface
                                     ? face(u, rows[k + 1].mid, laws[k], laws[k + 1])
                                     : numerical(u, rows[k + 1].mid, laws[k], laws[k + 1], opt.flux);
                    courant = std::max(courant,
                                       dt / v->dx * std::max({left.speed, right.speed, laws[k].radius(u)}));
                    double source = v->Cf * u.u();
                    if (opt.implicitFV) {
                        const auto &z = grid[j].cells[i];
                        source = v->Cf * (z.left.u.u() + 4 * z.mid.u.u() + z.right.u.u()) / 6.;
                    }
                    U end = old + (dt / v->dx) * (left.r - right.l) + U{0., dt * source};
                    if (final && (!valid(end) || !std::isfinite(laws[k].radius(end) + laws[k].p(end.a))))
                        throw std::domain_error("invalid implicit endpoint");
                    next[k] = end;
                    rows[k] = {old, u, end, left.r, right.l, source};
                    U diff = u - .5 * (old + end);
                    r[2 * k] = diff.a;
                    r[2 * k + 1] = diff.q;
                    left = right;
                }
            }
            return r;
        };
        constexpr double tol = 2.e-12;
        KrylovOptions controls;
        controls.relativeDifference = 2.e-7;
        controls.relativeLinearTolerance = .003;
        auto solution = interfaceNewtonKrylov(
            x, scale, scale, residual, [&](const Vector &) { return diag; }, tol, controls);
        auto r = residual(solution.nonlinear.x, true);
        double error = 0.;
        for (size_t i = 0; i < r.size(); i++) {
            if (!(std::abs(r[i]) <= tol * scale[i]))
                throw std::domain_error("implicit midpoint residual");
            error = std::max(error, std::abs(r[i]) / scale[i]);
        }
        size_t k = 0;
        if (check)
            for (auto v : vessels) {
                if (opt.implicitFV) {
                    // Valve gaps must use the same spatial traces at both
                    // accepted endpoints as at the nonlinear midpoint.
                    auto m = std::span(laws).subspan(k, v->M);
                    auto end = std::span(next).subspan(k, v->M);
                    std::vector<U> old(v->M);
                    for (int i = 0; i < v->M; i++)
                        old[i] = rows[k + i].initial;
                    auto first = [&](std::span<const U> u) {
                        return SmoothFV::transport(SmoothFV::interpolate(u, m, 0, -1, true, opt.cubicPort),
                                                   m.front());
                    };
                    auto last = [&](std::span<const U> u) {
                        return SmoothFV::transport(
                            SmoothFV::interpolate(u, m, v->M - 1, 1, true, opt.cubicPort), m.back());
                    };
                    U a = first(old), b = last(old);
                    v->cellAl_hat.front() = a.a;
                    v->cellQl_hat.front() = a.q;
                    v->cellAr_hat.back() = b.a;
                    v->cellQr_hat.back() = b.q;
                    check(v, first(end), last(end));
                } else
                    check(v, next[k], next[k + v->M - 1]);
                k += v->M;
            }
        history << macro << ',' << t + dt << ',' << dt << ',' << solution.nonlinear.iterations << ','
                << solution.linearIterations << ',' << solution.evaluations + 1 << ',' << error << ','
                << courant << '\n';
        k = 0;
        for (size_t j = 0; j < vessels.size(); j++) {
            auto v = vessels[j];
            if (cells.is_open())
                for (int i = 0; i < v->M; i++) {
                    auto &b = rows[k + i];
                    cells << t + dt << ',' << j << ',' << i << ',' << v->dx;
                    for (auto u : {b.initial, b.mid, b.next, b.left, b.right})
                        cells << ',' << u.a << ',' << u.q;
                    cells << ',' << b.source << '\n';
                }
            publish(*v, std::span<const U>(next).subspan(k, v->M));
            k += v->M;
        }
    }
};
} // namespace eon::cardio1d::shockfv
