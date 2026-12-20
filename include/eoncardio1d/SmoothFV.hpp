#pragma once
#include "CellEntropy.hpp"

namespace eon::cardio1d::shockfv {
// Reconstruct cell averages of (A-A0,Q) and point values of the wall law.
// P_i is the i-th cardinal polynomial on 0..4. Invert the cell-average
// operator on quartics with I - D^2/24 + 7 D^4/5760, also at the two ends.
struct SmoothFV {
    struct Weights {
        double wall[5]{}, mean[5]{};
    };
    static constexpr Weights weights(double x) {
        Weights result;
        for (int i = 0; i < 5; ++i) {
            double p[5]{1.};
            for (int k = 0; k < 5; k++)
                if (k != i) {
                    for (int j = 4; j >= 0; --j)
                        p[j] = ((x - k) * p[j] + (j ? p[j - 1] : 0.)) / (i - k);
                }
            result.wall[i] = p[0];
            result.mean[i] = p[0] - p[2] / 12. + 7. * p[4] / 240.;
        }
        return result;
    }
    struct Point {
        U u;
        Law m;
    };
    struct Cell {
        Point left, mid, right;
    };
    std::vector<Cell> cells;
    std::vector<Pair> faces;
    std::vector<double> g;
    std::vector<double> drag;
    using Mask = std::vector<unsigned char>;
    Mask low;
    bool inletFace = false, outletFace = false;
    // Mark troubled pairs, then exclude every quartic stencil touching
    // either cell (including the one-sided endpoint stencils). Freeze this
    // spatial choice across all stages of one conservative RK trial.
    static Mask sensor(std::span<const U> u, std::span<const Law> m) {
        const int n = int(u.size());
        Mask bad(n), result(n);
        for (int i = 0; i < n; i++) {
            if (std::abs(u[i].u()) >= .85 * m[i].c(u[i].a))
                bad[i] = 1;
            if (i && smoothBound(u.subspan(i - 1, 2), m.subspan(i - 1, 2)) <= 0.)
                bad[i - 1] = bad[i] = 1;
            if (i && i + 1 < n) {
                auto d = [&](int j) { return u[j].a - m[j].a0; };
                if (std::abs(d(i - 1) - 2 * d(i) + d(i + 1)) > .003 * m[i].a0 ||
                    std::abs(u[i - 1].u() - 2 * u[i].u() + u[i + 1].u()) > .003 * m[i].c(u[i].a))
                    bad[i] = 1;
            }
        }
        for (int i = 0; i < n; i++) {
            int base = std::clamp(i - 2, 0, n - 5);
            for (int j = 0; j < 5; j++)
                result[i] |= bad[base + j];
        }
        return result;
    }
    // Use the same space-time quadrature for momentum and mechanical work.
    // Only the right state update at face i belongs to cell i.
    void addDrag(const Artery &v, double weight) {
        drag.resize(cells.size(), 0.);
        for (size_t i = 0; i < cells.size(); ++i) {
            const auto &[l, b, r] = cells[i];
            const double a = l.u.u(), c = b.u.u(), d = r.u.u();
            double tau = -v.Cf * v.dx;
            if (tau < 0)
                throw std::invalid_argument("positive Cf in drag4");
            faces[i].r.q -= tau * (a + 4 * c + d) / 6.;
            drag[i] += weight * v.rho * tau * (a * a + 4 * c * c + d * d) / 6.;
        }
    }
    static double entropy(std::span<const U> u, std::span<const Law> m, int i) {
        double sum = 0.;
        for (int j : {-1, 0, 1}) {
            const auto q = interpolate(u, m, i, j);
            sum += (j ? 1. : 4.) * mechanical(q.u, q.m);
        }
        return sum / 6.;
    }
    // Include the resolved entropy variance as a pulse crosses the junction.
    // Add dissipation proportional to entropy-variable jumps only if needed.
    static void finish(std::span<const U> start, std::span<const Law> m, std::span<U> out,
                       std::vector<CellFlux> &f, double dt, Artery &v, size_t id, EntropyAudit &stats,
                       bool log, std::span<const double> drag, const Mask &low = {}) {
        const size_t n = start.size();
        const bool adaptive = !low.empty();
        const bool mixed = adaptive && std::find(low.begin(), low.end(), 1) != low.end();
        auto energy = [&](std::span<const U> u, size_t i, const Mask &mask) {
            return !mask.empty() && mask[i] ? mechanical(u[i], m[i]) : entropy(u, m, int(i));
        };
        std::vector<U> old(n), base(n), dir(n);
        std::vector<double> e0(n), diff(n), r(n), corr(n + 1);
        double tol = 0.;
        for (size_t i = 0; i < n; i++) {
            old[i] = {start[i].a, v.Qold[i]};
            base[i] = start[i] + (dt / v.dx) * (f[i].r - f[i + 1].l);
            if (!(valid(base[i]) && base[i].a >= .001 * start[i].a))
                throw std::domain_error("FV4 area bound");
            e0[i] = energy(start, i, low);
            tol += v.dx * (m[i].k + std::abs(m[i].pe)) * m[i].a0;
        }
        tol *= 4 * std::numeric_limits<double>::epsilon();
        double rate = 0.;
        for (size_t i = 1; i < n; i++) {
            if (mixed && !low[i - 1] && !low[i])
                continue;
            const auto &a = base[i - 1];
            const auto &b = base[i];
            double c = .5 * (m[i - 1].c(a.a) + m[i].c(b.a));
            double dv = (m[i].p(b.a) - m[i - 1].p(a.a)) / m[i].rho - .5 * (b.u() * b.u() - a.u() * a.u());
            double du = b.u() - a.u(), area = .5 * (a.a + b.a);
            U d{area * dv / c, area * c * du};
            dir[i - 1] = dir[i - 1] + (dt / v.dx) * d;
            dir[i] = dir[i] - (dt / v.dx) * d;
            rate += dt * m[i].rho * (d.a * dv + d.q * du);
        }
        double alpha = 0.;
        Mask endMask;
        long double sum = 0., amp = 0.;
        for (int it = 0;; it++) {
            sum = amp = 0.;
            for (size_t i = 0; i < n; i++) {
                out[i] = base[i] + alpha * dir[i];
                if (!(valid(out[i]) && out[i].a >= .001 * start[i].a))
                    throw std::domain_error("FV4 entropy area");
            }
            // The accepted state determines its own entropy quadrature.
            // Include a change of representation in this step's budget.
            if (adaptive)
                endMask = sensor(out, m);
            for (size_t i = 0; i < n; i++) {
                diff[i] = energy(out, i, endMask) - e0[i];
                r[i] = v.dx * diff[i] + dt * (f[i + 1].g - f[i].g);
                if (!drag.empty())
                    r[i] += drag[i];
                sum += r[i];
                amp += std::abs(r[i]);
            }
            if (sum <= tol)
                break;
            if (!(rate > 0.) || it >= 8)
                throw std::domain_error("FV4 entropy reference");
            alpha += 1.1 * double(sum) / rate;
            if (alpha > .25)
                throw std::domain_error("FV4 entropy viscosity");
        }
        double cap = smoothBound(start, m);
        if (mixed) {
            // Route only excess power. The suffix bound reserves enough
            // capacity on the right, the forward pass chooses the feasible
            // shared power closest to zero. No power crosses an endpoint.
            cap = 0.;
            for (auto state : {start, std::span<const U>(out)}) {
                double scale = 0.;
                for (size_t i = 1; i < n; i++) {
                    double c = m[i].c(state[i].a), du = state[i].u() - state[i - 1].u();
                    double da = (state[i].a - state[i - 1].a) / state[i].a;
                    scale = std::max(scale, m[i].rho * state[i].a * (c + std::abs(state[i].u())) *
                                                (du * du + c * c * da * da));
                }
                cap += scale;
            }
            long double suffix = 0.;
            for (size_t i = n - 1; i > 0; i--) {
                suffix += r[i] - tol / n;
                corr[i] = double(suffix / dt);
            }
            for (size_t i = 1; i < n; i++) {
                double upper = corr[i - 1] + (tol / n - r[i - 1]) / dt;
                corr[i] = std::min(upper, std::max(0., corr[i]));
                if (std::abs(corr[i]) > cap + tol / dt)
                    throw std::domain_error("adaptive power correction");
            }
        } else {
            long double prefix = 0.;
            for (size_t i = 1; i < n; i++) {
                prefix += (sum <= 0 && amp > 0 ? sum * std::abs(r[i - 1]) / amp : sum / n) - r[i - 1];
                corr[i] = double(prefix / dt);
                if (std::abs(corr[i]) > cap + tol / dt)
                    throw std::domain_error("FV4 power correction");
            }
        }
        if (drag.empty())
            for (auto &u : out)
                u.q *= std::exp(.5 * dt * v.Cf / u.a);
        for (size_t i = 0; i < n; i++) {
            double before = energy(old, i, low), after = energy(out, i, endMask);
            double loss = !drag.empty() ? drag[i] : v.Cf == 0 ? 0. : v.dx * (diff[i] + before - after);
            double left = f[i].g + corr[i], right = f[i + 1].g + corr[i + 1];
            double defect = v.dx * (after - before) + loss + dt * (right - left);
            double local = 128 * std::numeric_limits<double>::epsilon() * v.dx *
                           ((m[i].k + std::abs(m[i].pe)) * m[i].a0 + std::abs(before));
            if (!(loss >= -local && defect <= local))
                throw std::domain_error("FV4 cell entropy");
            stats.cellDefect = std::max(stats.cellDefect, defect);
            stats.networkDefect += defect;
            stats.frictionLoss += loss;
            ++stats.checks;
            if (log)
                stats.ledger.push_back(
                    {id, i, v.dx, out[i].a, before, after, left, right, 1., 1., loss, out[i].q, corr[i],
                     corr[i + 1], !adaptive || !low[i],
                     mixed && !low[i] && (!i || !low[i - 1]) && (i + 1 == n || !low[i + 1]) ? 0. : alpha});
        }
        stats.networkSupply += dt * (f.front().g - f.back().g);
        if (mixed) {
            for (size_t i = 1; i < n; i++)
                stats.limited += low[i] || low[i - 1];
        } else
            stats.limited += alpha > 0 ? n - 1 : 0;
    }
    static U transport(Point from, const Law &to) {
        if (from.m == to)
            return from.u;
        return equilibrium(to, from.u.q, from.m.head(from.u));
    }
    static Point interpolate(std::span<const U> u, std::span<const Law> m, int i, int side,
                             bool implicit = false, bool cubic = false, const Artery *lag = nullptr) {
        static constexpr auto table = []() {
            std::array<Weights, 11> a{};
            for (int j = 0; j < 11; j++)
                a[j] = weights(.5 * (j - 1));
            return a;
        }();
        int base = std::clamp(i - 2, 0, int(u.size()) - 5);
        auto &w = table[2 * (i - base) + side + 1];
        Law law = m[i];
        double da = u[i].a - m[i].a0, q = u[i].q;
        for (int j = 0; j < 5; ++j) {
            int k = base + j;
            law.a0 += w.wall[j] * (m[k].a0 - m[i].a0);
            law.k += w.wall[j] * (m[k].k - m[i].k);
            law.pe += w.wall[j] * (m[k].pe - m[i].pe);
            da += w.mean[j] * ((u[k].a - m[k].a0) - (u[i].a - m[i].a0));
            q += w.mean[j] * (u[k].q - u[i].q);
        }
        // A compact port closure avoids extrapolating an incoming valve
        // wave from a long one-sided stencil. Keep material interpolation.
        if (implicit && (i == 0 || i + 1 == int(u.size()))) {
            int k = i ? i - 1 : 1;
            double t = (i ? -.5 : .5) * side;
            da = u[i].a - m[i].a0 + t * ((u[k].a - m[k].a0) - (u[i].a - m[i].a0));
            q = u[i].q + t * (u[k].q - u[i].q);
            if (cubic) {
                // Invert the cell mean of a cubic. Dampen its extrapolation
                // for unresolved valve pulses. The normalized third difference
                // is O(dx^3), so the smooth-weight defect is O(dx^6).
                const double linearA = da, linearQ = q;
                constexpr double c[3][3] = {{-92, 52, -12}, {10, -8, 2}, {52, -20, 4}};
                const auto &row = c[1 + (i ? -side : side)];
                da = u[i].a - m[i].a0;
                q = u[i].q;
                double d3a = 0., d3q = 0.;
                for (int j = 1; j <= 3; ++j) {
                    int a = i ? i - j : i + j;
                    double x = (u[a].a - m[a].a0) - (u[i].a - m[i].a0), y = u[a].q - u[i].q;
                    double z = j == 1 ? 3. : (j == 2 ? -3. : 1.);
                    // Freeze only the smoothness indicator during Newton.
                    // The polynomial and every port unknown remain implicit.
                    d3a += z * (lag ? (lag->Aold[a] - m[a].a0) - (lag->Aold[i] - m[i].a0) : x);
                    d3q += z * (lag ? lag->Qold[a] - lag->Qold[i] : y);
                    da += row[j - 1] * x / 48.;
                    q += row[j - 1] * y / 48.;
                }
                const double speed = m[i].c(lag ? lag->Aold[i] : u[i].a), scale = .002 * m[i].a0;
                const double blend = 1. / (1. + (d3a * d3a + d3q * d3q / (speed * speed)) / (scale * scale));
                da = std::lerp(linearA, da, blend);
                q = std::lerp(linearQ, q, blend);
            }
        }
        U state{law.a0 + da, q};
        if (!(law.k > 0 && law.a0 > 0 && valid(state) && std::abs(state.u()) < law.c(state.a)))
            throw std::domain_error("FV4 trace outside positive subcritical branch");
        return {state, law};
    }
    // Publish endpoint traces in the same Q,H coordinates as the node solve.
    void reconstruct(Artery &v, std::span<const U> u, std::span<const Law> m, bool implicit = false,
                     bool cubic = false, bool freeze = true) {
        if (u.size() < 5)
            throw std::invalid_argument("FV4 needs M >= 5");
        cells.resize(u.size());
        for (int i = 0; i < v.M; i++) {
            if (!low.empty() && low[i]) {
                Point p{u[i], m[i]};
                cells[i] = {p, p, p};
                continue;
            }
            cells[i] = {interpolate(u, m, i, -1, implicit, cubic, freeze ? &v : nullptr),
                        interpolate(u, m, i, 0, implicit, cubic, freeze ? &v : nullptr),
                        interpolate(u, m, i, 1, implicit, cubic, freeze ? &v : nullptr)};
        }
        auto l = inletFace ? cells.front().left.u : transport(cells.front().left, m.front());
        auto r = outletFace ? cells.back().right.u : transport(cells.back().right, m.back());
        v.cellAl_hat.front() = l.a;
        v.cellQl_hat.front() = l.q;
        v.cellAr_hat.back() = r.a;
        v.cellQr_hat.back() = r.q;
    }
    double fluxes(const Artery &v, std::span<const Law> m) {
        size_t n = m.size();
        faces.resize(n + 1);
        g.resize(n + 1);
        auto edge = [&](size_t j, Point trace, U star, const Law &center) {
            auto value = transport({star, center}, trace.m);
            faces[j] = constant(value, trace.m);
            g[j] = power(star, center);
        };
        edge(0, cells.front().left, {v.A0Star, v.Q0Star}, inletFace ? cells.front().left.m : m.front());
        edge(n, cells.back().right, {v.AMStar, v.QMStar}, outletFace ? cells.back().right.m : m.back());
        for (size_t j = 1; j < n; j++) {
            const auto &l = cells[j - 1].right, &r = cells[j].left;
            if (!low.empty() && (low[j - 1] || low[j])) {
                faces[j] = entropyFace(l.u, r.u, l.m, r.m, g[j]);
                continue;
            }
            // One face law. The right perturbation is relative to its own A0.
            U y{l.m.a0 + (r.u.a - r.m.a0), r.u.q};
            faces[j] = entropyFace(l.u, y, l.m, l.m, g[j]);
        }
        // Integrate A dp on quadratic interpolants through the two traces
        // and the centre. Store the material source on the cell side only.
        for (size_t i = 0; i < n; i++) {
            const auto &[l, b, r] = cells[i];
            if (l.m == r.m && l.m == b.m)
                continue;
            double pl = l.m.p(l.u.a), pb = b.m.p(b.u.a), pr = r.m.p(r.u.a);
            double integral =
                (l.u.a * (-3 * pl + 4 * pb - pr) + 4 * b.u.a * (pr - pl) + r.u.a * (pl - 4 * pb + 3 * pr)) /
                6.;
            faces[i].r.q += r.m.phi(r.u.a) - l.m.phi(l.u.a) - integral / b.m.rho;
        }
        double speed = 0.;
        for (auto &x : faces) {
            if (!std::isfinite(x.speed + x.l.a + x.l.q + x.r.q))
                throw std::domain_error("invalid FV4 flux");
            speed = std::max(speed, x.speed);
        }
        return speed;
    }
};
} // namespace eon::cardio1d::shockfv
