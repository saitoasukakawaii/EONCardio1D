#pragma once
#include "NetworkEntropy.hpp"

namespace eon::cardio1d::shockfv {
// Time-integrated conservative fluxes use a single limiter per face.
// The two momentum components at a material interface contain its source.
struct CellFlux {
    U l{}, r{};
    double g = 0.;
    void add(const Pair &f, double power) {
        l = l + .5 * f.l;
        r = r + .5 * f.r;
        g += .5 * power;
    }
};

inline Pair entropyFace(U l, U r, const Law &ml, const Law &mr, double &g) {
    if (ml == mr) {
        U state{};
        auto f = homogeneous(l, r, ml, nullptr, &state);
        g = power(state, ml);
        return f;
    }
    // A stationary contact transmits one power Q * total pressure.
    auto t = connect(l, r, ml, mr);
    g = .5 * (power(t.l, ml) + power(t.r, mr));
    return {ml.flux(t.l), mr.flux(t.r),
            std::max({ml.radius(l), mr.radius(r), ml.radius(t.l), mr.radius(t.r)})};
}

// Bound the entropy-flux correction by a quadratic jump scale in watts.
// A negative result disables redistribution throughout this vessel.
inline double smoothBound(std::span<const U> v, std::span<const Law> m) {
    double cap = std::numeric_limits<double>::min();
    for (size_t i = 1; i < v.size(); i++) {
        const auto &a = m[i - 1], &b = m[i];
        double c = .5 * (a.c(v[i - 1].a) + b.c(v[i].a));
        double du = v[i].u() - v[i - 1].u(), da = (v[i].a - v[i - 1].a) / v[i].a;
        if (std::abs(du) > .05 * c || std::abs(da) > .06 || a.venous != b.venous ||
            std::abs(a.k - b.k) > .03 * b.k || std::abs(a.a0 - b.a0) > .03 * b.a0 || a.pe != b.pe)
            return -1.;
        cap = std::max(cap, b.rho * v[i].a * (c + std::abs(v[i].u())) * (du * du + c * c * da * da));
    }
    return cap;
}

struct LocalEntropy {
    std::vector<CellFlux> low, high;
    std::vector<U> mid;
    double prepare(int stage, std::span<const U> initial, std::span<const Law> m, std::span<const Pair> flux,
                   std::span<double> g, U left, U right, double lambda) {
        const auto v = stage ? std::span<const U>(mid) : initial;
        const auto n = v.size();
        if (!stage) {
            low.resize(n + 1);
            high.resize(n + 1);
            mid.resize(n);
        }
        g.front() = power(left, m.front());
        g.back() = power(right, m.back());
        double speed = 0.;
        U prev{};
        for (std::size_t i = 0; i <= n; ++i) {
            double gl = g[i];
            Pair base = i == 0 || i == n ? flux[i] : entropyFace(v[i - 1], v[i], m[i - 1], m[i], gl);
            speed = std::max(speed, base.speed);
            low[i].add(base, gl);
            high[i].add(flux[i], g[i]);
            if (i && !stage) {
                mid[i - 1] = v[i - 1] + lambda * (prev - base.l);
                if (!valid(mid[i - 1]))
                    throw std::domain_error("cell reference lost area");
            }
            prev = base.r;
        }
        return speed;
    }

    // Bound the Euler predictor locally. Charge each outgoing correction
    // against its donor only, then apply the same factor to both sides.
    void positivePredictor(std::span<U> candidate, double lambda) const {
        const auto n = candidate.size();
        bool needed = false;
        for (std::size_t i = 0; i < n; ++i)
            needed |= candidate[i].a < .01 * mid[i].a;
        if (!needed)
            return;
        std::vector<double> theta(n + 1, 1.);
        for (std::size_t i = 0; i < n; ++i) {
            double left = std::max(0., low[i].r.a - high[i].r.a);
            double right = std::max(0., high[i + 1].l.a - low[i + 1].l.a);
            double drain = 2. * lambda * (left + right);
            if (drain <= .99 * mid[i].a)
                continue;
            double cap = .99 * mid[i].a / drain;
            if (left > 0.)
                theta[i] = std::min(cap, theta[i]);
            if (right > 0.)
                theta[i + 1] = std::min(cap, theta[i + 1]);
        }
        for (std::size_t i = 0; i < n; ++i)
            candidate[i] = mid[i] + (2. * lambda) * (theta[i] * (high[i].r - low[i].r) -
                                                     theta[i + 1] * (high[i + 1].l - low[i + 1].l));
    }

    void finish(std::span<const U> initial, std::span<const Law> m, std::span<U> out, double dt, double dx,
                double drag, std::span<const double> initialQ, std::size_t vessel, EntropyAudit &stats,
                bool log, bool patch = false, bool smooth = false) const {
        const auto n = initial.size();
        const double lambda = dt / dx;
        std::vector<double> theta(n + 1, 1.);
        struct Update {
            U u;
            double left, right, defect;
        };
        auto evaluate = [&](std::size_t i, double a, double b) {
            const auto &l = low[i], &r = low[i + 1];
            const auto &x = high[i], &y = high[i + 1];
            U u = initial[i] + lambda * ((l.r + a * (x.r - l.r)) - (r.l + b * (y.l - r.l)));
            const double gl = l.g + a * (x.g - l.g), gr = r.g + b * (y.g - r.g);
            double e = valid(u) ? dx * (mechanical(u, m[i]) - mechanical(initial[i], m[i])) + dt * (gr - gl)
                                : std::numeric_limits<double>::infinity();
            return Update{u, gl, gr, e};
        };
        // Cell-mean entropy differs from the mean entropy at second order.
        // Redistribute only the zero-sum part of the residual. Neither
        // boundary power nor the net mechanical budget can be changed.
        std::vector<double> correction;
        const double cap = smooth ? smoothBound(initial, m) : -1.;
        if (cap > 0.) {
            auto budget = [&](double t) {
                long double sum = 0;
                for (size_t i = 0; i < n; i++) {
                    auto x = evaluate(i, t, t);
                    if (!(x.u.a >= .001 * initial[i].a && std::isfinite(x.defect)))
                        return false;
                    sum += x.defect;
                }
                return sum <= 0;
            };
            double t = 1.;
            if (!budget(t)) {
                double lo = 0, hi = 1;
                for (int k = 0; k < 32; k++) {
                    double mid = .5 * (lo + hi);
                    if (budget(mid))
                        lo = mid;
                    else
                        hi = mid;
                }
                t = lo;
            }
            if (t > 0.) {
                long double total = 0, weight = 0;
                std::vector<double> r(n);
                for (size_t i = 0; i < n; i++) {
                    r[i] = evaluate(i, t, t).defect;
                    total += r[i];
                    weight += std::abs(r[i]);
                }
                correction.resize(n + 1);
                long double sum = 0;
                for (size_t i = 1; i < n && weight > 0; i++) {
                    sum += total * std::abs(r[i - 1]) / weight - r[i - 1];
                    correction[i] = std::clamp(double(sum / dt), -cap, cap) / t;
                    theta[i] = t;
                }
            }
        }
        auto corrected = [&](size_t i, double a, double b) {
            auto z = evaluate(i, a, b);
            if (!correction.empty()) {
                z.left += a * correction[i];
                z.right += b * correction[i + 1];
                if (valid(z.u))
                    z.defect =
                        dx * (mechanical(z.u, m[i]) - mechanical(initial[i], m[i])) + dt * (z.right - z.left);
            }
            return z;
        };
        std::vector<double> tol(n);
        for (std::size_t i = 0; i < n; ++i) {
            const auto &law = m[i];
            tol[i] = 128. * std::numeric_limits<double>::epsilon() * dx *
                     ((law.k + std::abs(law.pe)) * law.a0 + std::abs(mechanical(initial[i], law)));
        }
        std::vector<bool> shock;
        if (patch) {
            shock.resize(n);
            for (std::size_t j = 1; j < n; ++j) {
                if (m[j] != m[j - 1])
                    continue;
                if (initial[j - 1].u() - initial[j].u() >
                    .025 * (m[j].c(initial[j - 1].a) + m[j].c(initial[j].a))) {
                    for (std::size_t k = j > 5 ? j - 5 : 0; k < std::min(n, j + 5); ++k)
                        shock[k] = true;
                }
            }
        }
        auto good = [&](std::size_t i, double a, double b) {
            const auto z = corrected(i, a, b);
            if (patch && shock[i] && i > 0 && i + 1 < n && m[i - 1] == m[i] && m[i + 1] == m[i]) {
                const auto base = evaluate(i, 0., 0.);
                const auto [lo, hi] =
                    std::minmax({initial[i - 1].a, initial[i].a, initial[i + 1].a, base.u.a});
                const double slack = 128. * std::numeric_limits<double>::epsilon() * hi;
                if (z.u.a < lo - slack || z.u.a > hi + slack)
                    return false;
            }
            return z.u.a >= .001 * initial[i].a && std::isfinite(z.defect) && z.defect <= tol[i];
        };
        auto bound = [&](std::size_t i, double a, double b) {
            if (good(i, a, b))
                return 1.;
            if (!good(i, 0., 0.))
                throw std::domain_error("cell entropy reference infeasible");
            double lo = 0., hi = 1.;
            for (int j = 0; j < 30; ++j) {
                const double t = .5 * (lo + hi);
                if (good(i, t * a, t * b))
                    lo = t;
                else
                    hi = t;
            }
            return lo;
        };
        // Reduce only corrections adjacent to a violating cell. Recheck its
        // neighbours after every sweep. A final convex split into two one-face
        // candidates gives a guaranteed admissible fallback for unresolved cells.
        for (int sweep = 0; sweep < 6; ++sweep) {
            bool changed = false;
            auto next = theta;
            for (std::size_t i = 0; i < n; ++i) {
                if (good(i, theta[i], theta[i + 1]))
                    continue;
                double t = bound(i, theta[i], theta[i + 1]);
                next[i] = std::min(next[i], t * theta[i]);
                next[i + 1] = std::min(next[i + 1], t * theta[i + 1]);
                changed = true;
            }
            if (!changed)
                break;
            theta.swap(next);
            if (sweep == 5) {
                if (patch) {
                    // Do not damp a distant front when a single face is
                    // unresolved. Remove its two corrections and recheck the
                    // only cells that may have lost feasibility.
                    std::vector<std::size_t> queue;
                    for (std::size_t i = 0; i < n; ++i)
                        if (!good(i, theta[i], theta[i + 1]))
                            queue.push_back(i);
                    while (!queue.empty()) {
                        const auto i = queue.back();
                        queue.pop_back();
                        if (good(i, theta[i], theta[i + 1]))
                            continue;
                        if (!good(i, 0., 0.))
                            throw std::domain_error("cell entropy reference infeasible");
                        if (i && theta[i] > 0.)
                            queue.push_back(i - 1);
                        if (i + 1 < n && theta[i + 1] > 0.)
                            queue.push_back(i + 1);
                        theta[i] = theta[i + 1] = 0.;
                    }
                    break;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    theta[i] *= bound(i, 2 * theta[i], 0.);
                    theta[i + 1] *= bound(i, 0., 2 * theta[i + 1]);
                }
            }
        }
        if (patch) {
            // A common reduction at both faces can unnecessarily damp one
            // neighbour. Recover each correction up to the intersection of
            // the two admissible intervals. Same-colour faces do not interact.
            for (std::size_t colour : {1u, 2u}) {
                for (std::size_t j = colour; j < n; j += 2) {
                    if (!correction.empty() || theta[j] >= 1. || shock[j - 1] || shock[j])
                        continue;
                    auto both = [&](double t) {
                        return good(j - 1, theta[j - 1], t) && good(j, t, theta[j + 1]);
                    };
                    if (both(1.)) {
                        theta[j] = 1.;
                        continue;
                    }
                    double lo = theta[j], hi = 1.;
                    for (int k = 0; k < 22; ++k) {
                        const double x = .5 * (lo + hi);
                        if (both(x))
                            lo = x;
                        else
                            hi = x;
                    }
                    theta[j] = lo;
                }
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto z = corrected(i, theta[i], theta[i + 1]);
            if (!good(i, theta[i], theta[i + 1]))
                throw std::domain_error("shared cell entropy correction failed");
            out[i] = z.u;
            out[i].q *= std::exp(.5 * dt * drag / z.u.a);
            const double friction =
                .5 * m[i].rho * dx *
                ((initialQ[i] * initialQ[i] - initial[i].q * initial[i].q) / initial[i].a +
                 (z.u.q * z.u.q - out[i].q * out[i].q) / z.u.a);
            stats.frictionLoss += friction;
            stats.cellDefect = std::max(stats.cellDefect, z.defect);
            stats.networkDefect += z.defect;
            ++stats.checks;
            if (log)
                stats.ledger.push_back({vessel, i, dx, z.u.a, mechanical({initial[i].a, initialQ[i]}, m[i]),
                                        mechanical(out[i], m[i]), z.left, z.right, theta[i], theta[i + 1],
                                        friction, out[i].q,
                                        correction.empty() ? 0. : theta[i] * correction[i],
                                        correction.empty() ? 0. : theta[i + 1] * correction[i + 1]});
        }
        for (std::size_t i = 1; i < n; ++i) {
            stats.minTheta = std::min(stats.minTheta, theta[i]);
            stats.limited += theta[i] < 1.;
        }
        stats.networkSupply += dt * (low.front().g - low.back().g);
    }
};
} // namespace eon::cardio1d::shockfv
