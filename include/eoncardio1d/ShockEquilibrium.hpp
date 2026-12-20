#pragma once
#include "ShockFlux.hpp"
#include "ShockSubcell.hpp"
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

// Recover the *single* bracket, including roots which coincide with a face.
// Never resolve an ambiguous or flat residual by choosing its first zero.
struct Location {
    int face;
    double x, residual;
};
inline Location locateRoot(std::span<const double> residual, double dx, double tol, bool maximum) {
    std::vector<double> roots;
    const int n = int(residual.size()) - 1;
    for (int i = 1; i < n; ++i) {
        double a = residual[i], b = residual[i + 1];
        if (!std::isfinite(a))
            continue;
        if (std::abs(a) <= tol) {
            if (maximum && !(residual[i - 1] > tol && b < -tol))
                continue;
            roots.push_back(i);
        } else if (std::isfinite(b) && std::abs(b) > tol && std::signbit(a) != std::signbit(b) &&
                   (!maximum || a > 0.)) {
            roots.push_back(i + a / (a - b));
        }
    }
    if (roots.size() != 1)
        throw std::invalid_argument("automatic control needs one isolated admissible root");
    const int f = int(std::lround(roots.front()));
    return {f, dx * roots.front(), residual[f]};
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
    const auto choice = s[sonic ? "sonicFace" : "jumpAt"];
    if (choice.as<std::string>() == "subcell") {
        if (sonic)
            subcellSonic(v, s, q, values);
        else
            subcellJump(v, s, q, values);
        v.steadyArea.resize(v.M);
        v.steadyFlow = q;
        for (int i = 0; i < v.M; ++i)
            v.steadyArea[i] = values[i].a;
        return;
    }
    const bool search = choice.as<std::string>() == "auto";
    int f = search ? -1 : choice.as<int>();
    auto law = [&](int i) { return Law{v.A0[i], v.beta[i], v.Pext[i] + v.Pdiastole, v.rho, v.isVein()}; };
    auto cell = [&](int i, int dir, bool fast, double h, bool save = true) {
        auto m = law(i);
        double q2 = q * q - dir * v.dx * v.Cf * q;
        if (!(q2 > 0))
            throw std::domain_error("friction grid too coarse");
        U z = equilibrium(m, std::copysign(std::sqrt(q2), q), h, fast);
        z.q = q;
        if (!valid(z) || (fast ? std::abs(z.u()) <= m.c(z.a) : std::abs(z.u()) >= m.c(z.a)))
            throw std::domain_error("reference leaves selected branch");
        if (save)
            values[i] = z;
        return h + dir * v.dx * v.Cf * q / (z.a * z.a);
    };
    double criticalPe = 0.;
    if (search) {
        if (v.M < 4 || s["curvature"] || s["throatPext"])
            throw std::invalid_argument("automatic control needs a resolved pressure field and M >= 4");
        const double nan = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> residual(v.M + 1, nan);
        if (sonic) {
            if (s["pressurePolynomial"]) {
                const auto p = s["pressurePolynomial"].as<std::vector<double>>();
                if (p.size() != 3)
                    throw std::invalid_argument("pressurePolynomial needs three coefficients");
                for (int i = 0; i < v.M; ++i) {
                    const double x = v.x0[i];
                    v.Pext[i] = p[0] + x * (p[1] + x * p[2]);
                    if (!std::isfinite(v.Pext[i]))
                        throw std::invalid_argument("invalid pressure polynomial");
                }
            }
            std::vector<double> critical(v.M), slope(v.M);
            for (int i = 0; i < v.M; ++i) {
                auto m = law(i);
                double ac = criticalArea(m, q);
                critical[i] = m.head({ac, q});
                slope[i] = v.Cf * q / (ac * ac);
            }
            for (int i = 1; i < v.M; ++i)
                residual[i] =
                    v.rho * ((critical[i] - critical[i - 1]) / v.dx - .5 * (slope[i] + slope[i - 1]));
            auto root = locateRoot(residual, v.dx, 1.e-7, true);
            f = root.face;
            // Quadratic interpolation of the critical head at the root, then
            // integrate friction over the subcell displacement to the face.
            int j = std::clamp(int(root.x / v.dx), 1, v.M - 2);
            double t = root.x / v.dx - (j + .5);
            double h = critical[j] + .5 * t * (critical[j + 1] - critical[j - 1]) +
                       .5 * t * t * (critical[j - 1] - 2 * critical[j] + critical[j + 1]);
            h += (f * v.dx - root.x) * .5 * (slope[f - 1] + slope[f]);
            auto m = law(f);
            m.a0 = .5 * (law(f - 1).a0 + m.a0);
            m.k = .5 * (law(f - 1).k + m.k);
            m.pe = 0.;
            criticalPe = v.rho * (h - m.head({criticalArea(m, q), q}));
            v.locatedX = root.x;
            v.locationResidual = root.residual;
        } else {
            if (!s["downstreamHeadPa"] || !s["headPa"] || v.Cf == 0.)
                throw std::invalid_argument("automatic jump needs friction and both boundary heads");
            double h = s["headPa"].as<double>() / v.rho, ht = s["downstreamHeadPa"].as<double>() / v.rho;
            if (!std::isfinite(h + ht))
                throw std::invalid_argument("invalid boundary heads");
            std::vector<double> tail(v.M + 1, nan);
            for (int i = d > 0 ? v.M - 1 : 0; i >= 0 && i < v.M; i -= d) {
                try {
                    ht = cell(i, -d, false, ht, false);
                } catch (const std::domain_error &) {
                    break;
                }
                tail[d > 0 ? i : i + 1] = ht;
            }
            for (int i = d > 0 ? 0 : v.M - 1; i + d >= 0 && i + d < v.M; i += d) {
                try {
                    h = cell(i, d, true, h, false);
                } catch (const std::domain_error &) {
                    break;
                }
                const int j = d > 0 ? i + 1 : i;
                if (!std::isfinite(tail[j]) || law(i) != law(i + d))
                    continue;
                const Law m = law(i);
                try {
                    U root = conjugateJump(equilibrium(m, q, h, true), m);
                    residual[j] = v.rho * (m.head(root) - tail[j]);
                } catch (const std::domain_error &) {
                    continue;
                }
            }
            const auto root = locateRoot(residual, v.dx, 1.e-8, false);
            f = root.face;
            v.locatedX = root.x;
            v.locationResidual = root.residual;
        }
        v.locatedFace = f;
        v.locatedJump = !sonic;
    }
    if (f <= 0 || f >= v.M)
        throw std::invalid_argument("transcritical face outside interior");
    const int before = d > 0 ? f - 1 : f, after = before + d;
    auto control = law(before);
    if (sonic && search) {
        control.a0 = .5 * (control.a0 + law(after).a0);
        control.k = .5 * (control.k + law(after).k);
    } else if (control.a0 != law(after).a0 || control.k != law(after).k)
        throw std::invalid_argument("transcritical face requires matching A0 and stiffness");
    if (sonic) {
        const double ac = criticalArea(control, q);
        control.pe = search ? criticalPe : s["throatPext"].as<double>() + v.Pdiastole;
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
