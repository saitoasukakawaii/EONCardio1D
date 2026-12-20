#pragma once
#include "ShockTube.hpp"
#include "JunctionRiemann.hpp"
#include <array>
#include <limits>

namespace eon::cardio1d::shockfv {
enum class Flux { godunov, ghrHll, dot, entropy };
enum class Space { constant, characteristic, weno5, hybridWeno5 };
inline bool usesWeno(Space s) {
    return s == Space::weno5 || s == Space::hybridWeno5;
}
struct Options {
    Flux flux = Flux::godunov;
    Space space = Space::characteristic;
    bool ader = false;
    double cfl = .45;
    bool subcriticalInterface = false;
    bool entropyBlend = false, frictionBalance = false, causalSplit = false;
    bool networkEntropy = false, transcritical = false, lossy = false;
    bool cellEntropy = false, cellLedger = false, patchEntropy = false;
    bool smoothEntropy = false, midpoint = false;
    bool fourth = false, implicitFV = false, gauss = false, adaptive = false;
    bool stageDrag = false, cubicPort = false;
};
inline double inverse(const Law &m, double p) {
    const double z = (p - m.pe) / m.k;
    if (!m.venous && z <= -1.)
        throw std::domain_error("pressure below arterial wall branch");
    const double a = m.a0 * (m.venous ? vein::ratioFromPressure(z) : (1. + z) * (1. + z));
    if (!(a > 0. && std::isfinite(a)))
        throw std::domain_error("pressure inversion failed");
    return a;
}

// On an isodischarge path, H'(log A)=c^2-u^2. A*c(A) is strictly increasing
// for both wall laws even though c(A) itself need not be monotone.
inline U equilibrium(const Law &m, double q, double h, bool fast = false) {
    double a = inverse(m, m.rho * h);
    if (q == 0)
        return {a, 0.};
    double lo = a, hi = a;
    auto sonic = [&](double x) { return x * m.c(x) <= std::abs(q); };
    if (sonic(a))
        throw std::domain_error("no subcritical head bracket");
    for (int k = 0; !sonic(lo); ++k) {
        if (k == 160)
            throw std::domain_error("unresolved critical area");
        lo *= .5;
    }
    hi = 2 * lo;
    for (int k = 0; k < 54; ++k) {
        const double x = .5 * (lo + hi);
        if (sonic(x))
            lo = x;
        else
            hi = x;
    }
    const double crit = hi;
    const double tol = 32 * std::numeric_limits<double>::epsilon() *
                       std::max({1., std::abs(h), m.k / m.rho, std::abs(m.pe) / m.rho});
    const double gap = m.head({crit, q}) - h;
    if (gap > tol)
        throw std::domain_error("no real steady continuation");
    if (gap >= -tol)
        return {crit, q};
    if (fast) {
        hi = crit;
        lo = crit;
        for (int k = 0; m.head({lo, q}) < h; ++k) {
            lo *= .5;
            if (k == 100)
                throw std::domain_error("unresolved supercritical area");
        }
    } else {
        lo = crit;
        hi = a;
    }
    for (int k = 0; k < 62; ++k) {
        const double x = .5 * (lo + hi);
        if (x == lo || x == hi)
            break;
        if ((m.head({x, q}) > h) != fast)
            hi = x;
        else
            lo = x;
    }
    U out{.5 * (lo + hi), q};
    if (!valid(out) || std::abs(m.head(out) - h) > 64 * tol)
        throw std::domain_error("steady continuation lost accuracy");
    return out;
}
inline Pair hll(U l, U r, const Law &m) {
    double cl = m.c(l.a), cr = m.c(r.a);
    double lo = std::min(l.u() - cl, r.u() - cr), hi = std::max(l.u() + cl, r.u() + cr);
    U f = lo >= 0   ? m.flux(l)
          : hi <= 0 ? m.flux(r)
                    : (1. / (hi - lo)) * (hi * m.flux(l) - lo * m.flux(r) + (hi * lo) * (r - l));
    return {f, f, std::max(std::abs(lo), std::abs(hi))};
}
// Osher-Dumbser viscosity on the straight conservative middle segment.
// The two outer stationary arcs of the path have B(W) W'=0, so both
// B(W) W' and |B(W)| W' vanish there. Their flux offsets are added below.
inline Pair osher(U l, U r, const Law &m) {
    constexpr double x = .38729833462074168852; // sqrt(3/5)/2
    constexpr double points[] = {.5 - x, .5, .5 + x}, weights[] = {5. / 18, 8. / 18, 5. / 18};
    U d = r - l, visc{};
    double speed = std::max(m.radius(l), m.radius(r));
    for (int k = 0; k < 3; ++k) {
        U v = l + points[k] * d;
        double c = m.c(v.a), lm = v.u() - c, lp = v.u() + c;
        double am = std::abs(lm) * (lp * d.a - d.q) / (2 * c);
        double ap = std::abs(lp) * (d.q - lm * d.a) / (2 * c);
        visc = visc + weights[k] * U{am + ap, lm * am + lp * ap};
        speed = std::max(speed, m.radius(v));
    }
    U f = .5 * (m.flux(l) + m.flux(r) - visc);
    return {f, f, speed};
}

// Relative entropy (reference pressure removed), normalized by density.
// The entropy flux is q*(H-pe/rho). Reference shifts cancel by mass balance.
inline double energy(U v, const Law &m) {
    const double r = v.a / m.a0, t = std::sqrt(r);
    // Primitive of wall pressure from A0; use a series near equilibrium.
    double e;
    if (!m.venous)
        e = (t - 1) * (t - 1) * (2 * t + 1) / 3.;
    else {
        double z = r - 1.;
        if (std::abs(z) < 1.e-4)
            e = z * z * (5.75 + z * (14.375 + z * (30.546875 + z * (42. - .4921875))));
        else
            e = (std::pow(r, 11) - 1) / 11. + 2 * (1 / t - 1);
    }
    return .5 * v.q * v.u() + m.a0 * m.k / m.rho * e;
}
inline double entropyFlux(U v, const Law &m) {
    return v.q * (.5 * v.u() * v.u() + (m.p(v.a) - m.pe) / m.rho);
}
// Increase LF viscosity until the intermediate state is admissible and
// satisfies the two-state entropy inequality. The FE update is then a
// convex combination of the cell and its two bar states for sum(dt*a/dx)<=1.
inline Pair entropyLF(U l, U r, const Law &m) {
    const U fl = m.flux(l), fr = m.flux(r);
    double a = std::max(m.radius(l), m.radius(r));
    const double el = energy(l, m), er = energy(r, m);
    for (int k = 0; k < 32; ++k, a *= 2.) {
        U mid = .5 * (l + r - (1 / a) * (fr - fl));
        const double e = .5 * (el + er - (entropyFlux(r, m) - entropyFlux(l, m)) / a);
        const double tol = 128 * std::numeric_limits<double>::epsilon() * (el + er + m.k * m.a0 / m.rho);
        if (valid(mid) && std::isfinite(e) && energy(mid, m) <= e + tol) {
            U f = .5 * (fl + fr - a * (r - l));
            return {f, f, a};
        }
    }
    throw std::domain_error("entropy LF failed to bracket an admissible bar state");
}
inline Pair junctionFace(U l, U r, const Law &ml, const Law &mr) {
    auto ray = [](U v, const Law &m, double sign) {
        return jrs::Ray{
            {m.venous ? jrs::Law::vein : jrs::Law::artery, m.a0, m.k, m.rho, m.pe}, v.a, sign * v.u()};
    };
    const auto sol = jrs::solve(std::array{ray(l, ml, -1.), ray(r, mr, 1.)});
    const auto &x = sol.face[0];
    const auto &y = sol.face[1];
    double q = .5 * (y.q - x.q);
    U a{x.area, q}, b{y.area, q};
    return {ml.flux(a), mr.flux(b),
            std::max({ml.radius(l), mr.radius(r), ml.radius(a), mr.radius(b), std::abs(x.waveSpeed),
                      std::abs(y.waveSpeed)})};
}
inline Pair numerical(U l, U r, const Law &ml, const Law &mr, Flux kind) {
    if (!valid(l) || !valid(r) || ml.rho != mr.rho)
        throw std::domain_error("invalid face data");
    if (ml == mr) {
        if (l.a == r.a && l.q == r.q)
            return constant(l, ml);
        switch (kind) {
        case Flux::ghrHll:
            return hll(l, r, ml);
        case Flux::dot:
            return osher(l, r, ml);
        case Flux::entropy:
            return entropyLF(l, r, ml);
        case Flux::godunov:
            return homogeneous(l, r, ml);
        }
    }
    if (kind == Flux::entropy)
        throw std::invalid_argument("LLF needs a uniform law per vessel");
    const bool fastL = std::abs(l.u()) >= ml.c(l.a), fastR = std::abs(r.u()) >= mr.c(r.a);
    const double speed = std::max(ml.radius(l), mr.radius(r));
    if (kind == Flux::godunov || ml.venous != mr.venous || fastL != fastR) {
        if (fastL || fastR)
            return junctionFace(l, r, ml, mr);
        return face(l, r, ml, mr);
    }
    // GHR common material. Pimentel-Garcia et al. (2023), sec. 3.2.
    Law m = ml;
    m.a0 = std::max(ml.a0, mr.a0);
    m.pe = std::min(ml.pe, mr.pe);
    m.k = l.a <= m.a0 && r.a <= m.a0   ? std::max(ml.k, mr.k)
          : l.a >= m.a0 && r.a >= m.a0 ? std::min(ml.k, mr.k)
                                       : .5 * (ml.k + mr.k);
    U x = equilibrium(m, l.q, ml.head(l), fastL);
    U y = equilibrium(m, r.q, mr.head(r), fastR);
    const auto f = kind == Flux::dot ? osher(x, y, m) : hll(x, y, m);
    return {{f.l.a, ml.flux(l).q + (f.l.q - m.flux(x).q)},
            {f.l.a, mr.flux(r).q + (f.r.q - m.flux(y).q)},
            std::max(speed, f.speed)};
}
} // namespace eon::cardio1d::shockfv
