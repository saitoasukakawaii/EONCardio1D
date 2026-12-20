#pragma once
#include "ShockFlux.hpp"
#include "Artery.h"

namespace eon::cardio1d::shockfv {
inline double criticalArea(const Law &, double);
inline U conjugateJump(U, const Law &);

// Continuous control in a prismatic tube loaded by a quadratic pressure.
// In z=log(A/Ac), (c^2-u^2) z' = B expm1(-2z) - 2 p2 (x-xc)/rho.
// Differentiate once at the regular singular point to start either march.
inline void subcellSonic(Artery &v, const YAML::Node &s, double q, std::vector<U> &values) {
    if (!s["pressurePolynomial"] || s["throatPext"] || s["curvature"])
        throw std::invalid_argument("subcell throat requires pressurePolynomial");
    auto p = s["pressurePolynomial"].as<std::vector<double>>();
    if (p.size() != 3 || !std::isfinite(p[0] + p[1] + p[2]) || !(p[2] < 0.))
        throw std::invalid_argument("subcell throat requires a concave quadratic");
    Law m{v.A0[0], v.beta[0], 0., v.rho, v.isVein()};
    double ac = criticalArea(m, q), B = v.Cf * q / (ac * ac), k = p[2] / v.rho;
    double xc = (v.rho * B - p[1]) / (2 * p[2]);
    if (!(xc > 0. && xc < v.M * v.dx))
        throw std::invalid_argument("subcell throat outside vessel");
    double r = ac / m.a0;
    double pos = m.k / m.rho * (m.venous ? 10. * std::pow(r, 10) : .5 * std::sqrt(r));
    double neg = m.venous ? 1.5 * m.k / m.rho * std::pow(r, -1.5) : 0.;
    double D = (m.venous ? 12. : 2.5) * pos + .5 * neg;
    double slope = (-B - std::copysign(std::sqrt(B * B - 2. * D * k), q)) / D;
    auto rhs = [&](double x, double z) {
        if (x == 0.)
            return slope;
        double u = std::expm1(-2 * z);
        double gap = pos * (std::expm1((m.venous ? 10. : .5) * z) - u) + neg * (std::expm1(-1.5 * z) - u);
        return (B * u - 2. * k * x) / gap;
    };
    for (int i = 0; i < v.M; ++i) {
        if (v.A0[i] != m.a0 || v.beta[i] != m.k)
            throw std::invalid_argument("subcell throat needs uniform wall parameters");
        double x = v.x0[i];
        v.Pext[i] = p[0] + x * (p[1] + x * p[2]);
        values[i] = {0., q};
    }
    int face = int(std::lround(xc / v.dx));
    if (std::abs(xc - face * v.dx) < 1.e-12 * v.dx)
        xc = face * v.dx;
    int cut = std::min(v.M - 1, xc == face * v.dx ? face : int(std::floor(xc / v.dx)));
    for (int dir : {-1, 1}) {
        double x = 0., z = 0.;
        for (int i = cut; i >= 0 && i < v.M; i += dir) {
            double edge = (i + (dir > 0)) * v.dx - xc;
            double ds = (edge - x) / 4.;
            if (ds == 0.)
                continue;
            for (int j = 0; j < 4; ++j) {
                double a = rhs(x, z), z2 = z + .5 * ds * a;
                double b = rhs(x + .5 * ds, z2), z3 = z + .5 * ds * b;
                double c = rhs(x + .5 * ds, z3), z4 = z + ds * c;
                double e = rhs(x + ds, z4);
                values[i].a += std::abs(ds) * ac *
                               (std::exp(z) + 2 * std::exp(z2) + 2 * std::exp(z3) + std::exp(z4)) /
                               (6 * v.dx);
                z += ds * (a + 2 * b + 2 * c + e) / 6.;
                x += ds;
                if (!(dir * q * z < 0. && std::isfinite(z)))
                    throw std::domain_error("invalid sonic continuation");
            }
            x = edge;
        }
    }
    v.locatedX = xc;
    v.locatedFace = face;
    v.locatedJump = false;
    v.locationResidual = p[1] + 2 * p[2] * face * v.dx - v.rho * B;
    v.cutIndex = cut;
    double left = (xc - cut * v.dx) / v.dx;
    v.cutFraction = q > 0. ? 1. - left : left;
    v.cutUp = v.cutDown = ac;
    v.cutError = 0.;
}

// Integrate the steady discharge law on a constant piece of wall.
// Z' = A^2 c^2 - Q^2 in log(A); the integral of A Z' gives volume.
// Both differences are evaluated with expm1 to resolve nearly flat states.
struct SteadyPiece {
    Law m;
    double q, cf;
    double difference(double a, double b, int moment) const {
        double r = a / m.a0, t = std::log1p((b - a) / a);
        auto delta = [&](double k) { return std::expm1(k * t) / k; };
        double c = m.venous ? 10. * std::pow(r, 10) * delta(12 + moment) +
                                  1.5 * std::pow(r, -1.5) * delta(.5 + moment)
                            : .5 * std::sqrt(r) * delta(2.5 + moment);
        return (moment ? a : 1.) * (m.k / m.rho * a * a * c - q * q * (moment ? delta(1.) : t));
    }
    double march(double a, double ds, bool fast) const {
        if (ds == 0.)
            return a;
        const double target = cf * q * ds;
        double ac = criticalArea(m, q);
        if ((fast ? a >= ac : a <= ac) || !std::isfinite(target))
            throw std::domain_error("invalid subcell branch");
        double u = a, v = ac;
        if (target < 0.) {
            if (difference(a, v, 0) > target)
                throw std::domain_error("subcell branch choked");
        } else {
            v = a;
            for (int k = 0; difference(a, v, 0) < target; ++k) {
                if (k >= 80)
                    throw std::domain_error("unbracketed subcell branch");
                v *= fast ? .5 : 2.;
            }
        }
        for (int k = 0; k < 64; ++k) {
            double b = .5 * (u + v);
            if (b == u || b == v)
                break;
            if ((difference(a, b, 0) < target) == (target > 0.))
                u = b;
            else
                v = b;
        }
        return .5 * (u + v);
    }
    double average(double a, double b) const {
        if (std::abs(b - a) < 1.e-9 * a)
            return .5 * (a + b);
        return difference(a, b, 1) / difference(a, b, 0);
    }
};

// Sample the two boundary-value branches independently. Only the cell
// containing the jump is cut, and its conservative average stays on the
// original grid. No CFL restriction proportional to the shorter cut length.
inline void subcellJump(Artery &v, const YAML::Node &s, double q, std::vector<U> &values) {
    if (!s["downstreamHeadPa"] || !s["headPa"] || !(v.Cf < 0.) || s["pressurePolynomial"])
        throw std::invalid_argument("subcell jump needs friction and two boundary heads");
    int d = q > 0. ? 1 : -1, n = v.M;
    const double dx = v.dx;
    auto index = [&](int k) { return d > 0 ? k : n - 1 - k; };
    auto piece = [&](int k) {
        int i = index(k);
        return SteadyPiece{{v.A0[i], v.beta[i], v.Pext[i] + v.Pdiastole, v.rho, v.isVein()}, q, v.Cf};
    };
    struct Segment {
        double a = 0., b = 0.;
    };
    std::vector<Segment> fast(n), slow(n);
    for (bool forward : {true, false}) {
        double h = s[forward ? "headPa" : "downstreamHeadPa"].as<double>() / v.rho;
        if (!std::isfinite(h))
            throw std::invalid_argument("invalid subcell boundary head");
        for (int k = forward ? 0 : n - 1; k >= 0 && k < n; k += forward ? 1 : -1) {
            auto z = piece(k);
            try {
                double a = equilibrium(z.m, q, h, forward).a;
                double b = z.march(a, forward ? d * dx : -d * dx, forward);
                if (forward)
                    fast[k] = {a, b};
                else
                    slow[k] = {b, a};
                h = z.m.head({b, q});
            } catch (const std::domain_error &) {
                break;
            }
        }
    }
    int cut = -1;
    double fraction = 0., fs = 0., ss = 0., headDefect = 0., faceDefect = 0.;
    for (int k = 0; k < n; ++k) {
        if (!fast[k].a || !slow[k].a)
            continue;
        auto z = piece(k);
        auto mismatch = [&](double a, double b) {
            return v.rho * (z.m.head(conjugateJump({a, q}, z.m)) - z.m.head({b, q}));
        };
        const double l = mismatch(fast[k].a, slow[k].a), r = mismatch(fast[k].b, slow[k].b);
        constexpr double tol = 1.e-8;
        if (std::abs(l) <= tol && std::abs(r) <= tol)
            throw std::invalid_argument("unresolved subcell jump residual");
        if (std::abs(l) > tol && std::abs(r) > tol && std::signbit(l) == std::signbit(r))
            continue;
        double lo = 0., hi = 1.;
        if (std::abs(l) <= tol)
            hi = 0.;
        else if (std::abs(r) <= tol)
            lo = 1.;
        else
            for (int j = 0; j < 48; ++j) {
                double t = .5 * (lo + hi);
                auto f = mismatch(z.march(fast[k].a, t * d * dx, true),
                                  z.march(slow[k].b, (t - 1) * d * dx, false));
                if (std::signbit(l) == std::signbit(f))
                    lo = t;
                else
                    hi = t;
            }
        double t = .5 * (lo + hi);
        if ((t == 0. && (k == 0 || z.m != piece(k - 1).m)) ||
            (t == 1. && (k + 1 == n || z.m != piece(k + 1).m)))
            continue;
        if (cut >= 0 && cut + 1 == k && fraction == 1. && t == 0.)
            continue;
        if (cut >= 0)
            throw std::invalid_argument("ambiguous subcell jump");
        cut = k;
        fraction = t;
        fs = z.march(fast[k].a, t * d * dx, true);
        ss = z.march(slow[k].b, (t - 1) * d * dx, false);
        headDefect = mismatch(fs, ss);
        faceDefect = t < .5 ? l : r;
        if (!(std::abs(headDefect) <= tol && z.m.head({fs, q}) > z.m.head({ss, q})))
            throw std::domain_error("subcell jump closure failed");
    }
    if (cut < 0)
        throw std::invalid_argument("no admissible subcell jump");
    for (int k = 0; k < n; ++k) {
        auto z = piece(k);
        double a = k < cut ? z.average(fast[k].a, fast[k].b)
                   : k > cut
                       ? z.average(slow[k].a, slow[k].b)
                       : fraction * z.average(fast[k].a, fs) + (1. - fraction) * z.average(ss, slow[k].b);
        values[index(k)] = {a, q};
    }
    v.locatedX = (d > 0 ? cut + fraction : n - cut - fraction) * dx;
    v.locatedFace = index(cut) + int(d > 0 ? fraction >= .5 : fraction < .5);
    v.locationResidual = faceDefect;
    v.locatedJump = true;
    v.cutIndex = index(cut);
    v.cutFraction = fraction;
    v.cutUp = fs;
    v.cutDown = ss;
    v.cutError = headDefect;
}
} // namespace eon::cardio1d::shockfv
