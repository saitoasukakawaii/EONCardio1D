#pragma once
#include "ShockFlux.hpp"
#include "Artery.h"

namespace eon::cardio1d::shockfv {
inline double criticalArea(const Law &m, double q) {
    double lo = 0., hi = m.a0;
    while (hi * m.c(hi) < std::abs(q)) {
        hi *= 2;
        if (!std::isfinite(hi))
            throw std::domain_error("critical area not bracketed");
    }
    for (int i = 0; i < 90; ++i) {
        const double a = .5 * (lo + hi);
        if (a * m.c(a) < std::abs(q))
            lo = a;
        else
            hi = a;
    }
    return hi;
}
inline U conjugateJump(U upstream, const Law &m) {
    if (!(std::abs(upstream.u()) > m.c(upstream.a)))
        throw std::domain_error("jump needs supercritical upstream");
    const double q = upstream.q, target = m.flux(upstream).q;
    double lo = criticalArea(m, q), hi = lo;
    for (int j = 0; m.flux({hi, q}).q < target; ++j) {
        if (j >= 80)
            throw std::domain_error("jump not bracketed");
        hi *= 2;
    }
    for (int k = 0; k < 70; ++k) {
        double a = .5 * (lo + hi);
        if (m.flux({a, q}).q < target)
            lo = a;
        else
            hi = a;
    }
    U down{hi, q};
    if (!(m.head(down) < m.head(upstream) && std::abs(down.u()) < m.c(hi)))
        throw std::domain_error("non-dissipative hydraulic jump");
    return down;
}

// March total head in the direction of flow, or backwards from the
// sonic control. Midpoint friction moves the q^2 term in the root equation
// to q^2 - ds Cf q. Only the inversion uses this effective discharge.
inline void transcriticalReference(Artery &v, const YAML::Node &s, std::vector<U> &values) {
    const double q = s["Q"].as<double>();
    if (!std::isfinite(q) || q == 0.)
        throw std::invalid_argument("transcritical reference needs nonzero Q");
    const int d = q > 0 ? 1 : -1;
    const bool sonic = s["sonicFace"].IsDefined();
    if (sonic == s["jumpAt"].IsDefined())
        throw std::invalid_argument("choose sonicFace or jumpAt");
    const int f = s[sonic ? "sonicFace" : "jumpAt"].as<int>();
    if (f <= 0 || f >= v.M)
        throw std::invalid_argument("transcritical face outside interior");
    auto law = [&](int i) { return Law{v.A0[i], v.beta[i], v.Pext[i] + v.Pdiastole, v.rho, v.isVein()}; };
    const int before = d > 0 ? f - 1 : f, after = before + d;
    auto control = law(before);
    if (control.a0 != law(after).a0 || control.k != law(after).k)
        throw std::invalid_argument("transcritical face requires matching A0 and stiffness");
    auto cell = [&](int i, int dir, bool fast, double h) {
        auto m = law(i);
        double q2 = q * q - dir * v.dx * v.Cf * q;
        if (!(q2 > 0))
            throw std::domain_error("friction grid too coarse");
        U z = equilibrium(m, std::copysign(std::sqrt(q2), q), h, fast);
        z.q = q;
        if (!valid(z) || (fast ? std::abs(z.u()) <= m.c(z.a) : std::abs(z.u()) >= m.c(z.a)))
            throw std::domain_error("reference leaves selected branch");
        values[i] = z;
        return h + dir * v.dx * v.Cf * q / (z.a * z.a);
    };
    if (sonic) {
        const double ac = criticalArea(control, q);
        control.pe = s["throatPext"].as<double>() + v.Pdiastole;
        if (!std::isfinite(control.pe))
            throw std::invalid_argument("invalid throat pressure");
        if (s["curvature"]) {
            const double k = s["curvature"].as<double>();
            if (!(k > 0 && std::isfinite(k)))
                throw std::invalid_argument("invalid pressure curvature");
            // Smooth prescribed loading satisfying the sonic compatibility condition.
            for (int i = 0; i < v.M; ++i) {
                if (law(i).a0 != control.a0 || law(i).k != control.k)
                    throw std::invalid_argument("quadratic throat requires a uniform wall");
                const double x = (i + .5 - f) * v.dx;
                v.Pext[i] = control.pe - v.Pdiastole + v.rho * v.Cf * q * x / (ac * ac) - k * x * x;
            }
        }
        const double h = control.head({ac, q});
        double left = h, right = h;
        for (int i = before; i >= 0 && i < v.M; i -= d)
            left = cell(i, -d, false, left);
        for (int i = after; i >= 0 && i < v.M; i += d)
            right = cell(i, d, true, right);
    } else {
        if (control != law(after))
            throw std::invalid_argument("hydraulic jump needs identical wall laws");
        double h = s["headPa"].as<double>() / v.rho;
        if (!std::isfinite(h))
            throw std::invalid_argument("invalid headPa");
        for (int i = d > 0 ? 0 : v.M - 1; i != after; i += d)
            h = cell(i, d, true, h);
        auto downstream = conjugateJump(equilibrium(control, q, h, true), control);
        h = control.head(downstream);
        for (int i = after; i >= 0 && i < v.M; i += d)
            h = cell(i, d, false, h);
    }
    v.steadyArea.resize(v.M);
    v.steadyFlow = q;
    for (int i = 0; i < v.M; ++i)
        v.steadyArea[i] = values[i].a;
}

// Centered path source at a material change, exact Godunov on a single
// material. Subtract the identical spatial operator on the reference;
// the mass component remains a single shared interface flux.
inline Pair perturbationFace(U l, U r, const Law &ml, const Law &mr) {
    if (ml == mr)
        return homogeneous(l, r, ml);
    const double a = .5 * (l.a + r.a);
    const double source = mr.phi(a) - ml.phi(a) - a * (mr.p(a) - ml.p(a)) / ml.rho;
    const double speed = std::max(ml.radius(l), mr.radius(r));
    const U f = .5 * (ml.flux(l) + mr.flux(r) - speed * (r - l));
    return {f - U{0., .5 * source}, f + U{0., .5 * source}, speed};
}
} // namespace eon::cardio1d::shockfv
