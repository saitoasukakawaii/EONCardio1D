#pragma once
#include "ShockFlux.hpp"

namespace eon::cardio1d::shockfv {

// Integrate dH/dx=Cf*Q/A^2 within each piecewise constant material.
// Z'(log A)=A^2 c^2-Q^2 is positive on the subcritical branch.
// Use expm1 to evaluate Z(A exp(z))-Z(A) even for very small friction.
inline U frictionTrace(U u, const Law &m, double cfDx) {
    if (u.q == 0.)
        return u;
    if (std::abs(u.u()) >= m.c(u.a))
        throw std::domain_error("friction balance needs subcritical flow");
    if (cfDx == 0.)
        return u;
    const double target = cfDx * u.q, r = u.a / m.a0, q2 = u.q * u.q;
    const double k = u.a * u.a * m.k / m.rho;
    const double a = k * (m.venous ? 10 * std::pow(r, 10) : .5 * std::sqrt(r));
    const double b = m.venous ? k * 1.5 * std::pow(r, -1.5) : 0.;
    const double p = m.venous ? 12. : 2.5;
    auto residual = [&](double z) {
        return a * std::expm1(p * z) / p + 2 * b * std::expm1(.5 * z) - q2 * z - target;
    };
    auto derivative = [&](double z) { return a * std::exp(p * z) + b * std::exp(.5 * z) - q2; };
    double lo = 0., hi = 0.;
    if (target < 0) {
        lo = -1.;
        while (derivative(lo) > 0 && residual(lo) > 0 && lo > -500.)
            lo *= 2;
        if (derivative(lo) <= 0) {
            double l = lo, r = 0.;
            for (int j = 0; j < 60; ++j) {
                const double z = .5 * (l + r);
                if (derivative(z) > 0)
                    r = z;
                else
                    l = z;
            }
            lo = r;
        }
        if (residual(lo) >= 0.)
            throw std::domain_error("friction path reaches sonic point");
    } else {
        hi = 1.;
        while (residual(hi) < 0. && hi < 64.)
            hi *= 2;
    }
    double z = 0.;
    for (int j = 0; j < 80; ++j) {
        const double f = residual(z);
        if (std::abs(f) <= 2.e-13 * std::abs(target)) {
            U t{u.a * std::exp(z), u.q};
            if (valid(t) && std::abs(t.u()) < m.c(t.a))
                return t;
            break;
        }
        if (f < 0)
            lo = z;
        else
            hi = z;
        double next = z - f / derivative(z);
        z = next > lo && next < hi ? next : .5 * (lo + hi);
    }
    throw std::domain_error("no subcritical friction continuation");
}

struct CellRecord {
    std::size_t vessel, index;
    double dx, area, before, after, left, right, thetaLeft, thetaRight, drag, discharge;
    double correctionL = 0., correctionR = 0.;
    bool integrated = false;
    double viscosity = 0.;
};
struct EntropyAudit {
    double cellDefect = 0.;
    std::size_t checks = 0;
    std::vector<CellRecord> ledger;
    double networkSupply = 0., networkDefect = 0., frictionLoss = 0.;
    double minTheta = 1., maxDefect = 0., supply = 0.;
    std::size_t limited = 0;
};

// A common coefficient per vessel conserves both integrated fluxes, since
// both trajectories share the boundary fluxes at each SSPRK2 stage.
struct EntropyGuard {
    std::vector<U> mid;
    double supply = 0.;
    static double areaWeight(std::span<const U> low, std::span<const U> high) {
        double t = 1.;
        for (std::size_t i = 0; i < low.size(); ++i) {
            if (!valid(low[i]))
                throw std::domain_error("inadmissible LLF reference");
            if (!std::isfinite(high[i].a) || !std::isfinite(high[i].q))
                throw std::domain_error("nonfinite high order state");
            if (high[i].a < .01 * low[i].a)
                t = std::min(t, .99 * low[i].a / (low[i].a - high[i].a));
        }
        return t;
    }
    static U blend(U low, U high, double t) { return t == 1. ? high : (1. - t) * low + t * high; }
    // Convexity of the mechanical entropy makes the feasible set an interval.
    static double weight(std::span<const U> low, std::span<const U> high, const Law &m, long double bound) {
        const auto feasible = [&](double t) {
            long double total = 0.;
            for (std::size_t i = 0; i < low.size(); ++i) {
                const auto u = blend(low[i], high[i], t);
                if (!valid(u))
                    return false;
                total += energy(u, m);
            }
            return total <= bound;
        };
        double l = 0., h = areaWeight(low, high);
        if (feasible(h))
            return h;
        if (!feasible(0.))
            throw std::domain_error("LLF entropy budget exceeded");
        for (int i = 0; i < 44; ++i) {
            const double t = .5 * (l + h);
            if (feasible(t))
                l = t;
            else
                h = t;
        }
        return l;
    }
    void apply(int stage, const Law &m, std::span<const U> start, std::span<U> high, const Pair &left,
               const Pair &right, double dt, double dx, double cfl, EntropyAudit &audit);
};
} // namespace eon::cardio1d::shockfv
