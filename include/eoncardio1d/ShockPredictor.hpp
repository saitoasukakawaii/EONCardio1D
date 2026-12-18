#pragma once
#include "ShockFlux.hpp"
namespace eon::cardio1d::shockfv {
struct Jet {
    U v, dx, dxx;
};
struct ScalarJet {
    double v, dx, dxx;
};
// Left trace at i+1/2 from cell averages. Derivatives use the same
// nonlinear weights as the trace, in coordinates measured in cell widths.
inline ScalarJet weno(const std::array<double, 5> &y) {
    auto [a, b, c, d, e] = y;
    const double curvature[] = {a - 2 * b + c, b - 2 * c + d, c - 2 * d + e};
    const double slope[] = {.5 * (a - 4 * b + 3 * c), .5 * (d - b), .5 * (-3 * c + 4 * d - e)};
    double B[3], w[3], sum = 0., scale = 0.;
    for (double v : y)
        scale = std::max(scale, std::abs(v - c));
    if (scale == 0)
        return {c, 0., 0.};
    for (int k = 0; k < 3; ++k)
        B[k] = (13. / 12) * curvature[k] * curvature[k] + slope[k] * slope[k];
    constexpr double linear[] = {.1, .6, .3};
    for (int k = 0; k < 3; ++k) {
        const double t = (B[0] - B[2]) / (B[k] + 1.e-12 * scale * scale + 1.e-300);
        w[k] = linear[k] * (1 + t * t);
        sum += w[k];
    }
    ScalarJet out{c, 0., 0.};
    for (int k = 0; k < 3; ++k) {
        double b1 = w[k] / sum * slope[k], b2 = w[k] / sum * curvature[k];
        out.v += .5 * b1 + b2 / 12;
        out.dx += b1 + .5 * b2;
        out.dxx += b2;
    }
    return out;
}
// Check the entire reconstruction stencil for a compressive velocity jump.
// The threshold is a fraction of the mean local wave speed. It is independent
// of the choice of units, the direction of the trace and the absolute flow.
inline bool compression(std::span<const U, 5> v, const Law &m) {
    constexpr double threshold = .05;
    for (int k = 1; k < 5; ++k) {
        double du = v[k - 1].u() - v[k].u();
        if (du > 0 && du > .5 * threshold * (m.c(v[k - 1].a) + m.c(v[k].a)))
            return true;
    }
    return false;
}
inline Jet reconstruct(std::span<const U> v, std::span<const Law> law, int i, int side, Space space) {
    const int n = int(v.size());
    U b = v[i];
    const Law &m = law[i];
    if (space == Space::constant || i == 0 || i + 1 == n || m != law[i - 1] || m != law[i + 1])
        return {b, {}, {}};
    const bool full = usesWeno(space) && i >= 2 && i + 2 < n && m == law[i - 2] && m == law[i + 2];
    const bool compressive = full && space == Space::hybridWeno5 &&
                             compression(std::span<const U, 5>(v.data() + i - 2, 5), m);
    if (full && !compressive) {
        double c = m.c(b.a), lm = b.u() - c, lp = b.u() + c;
        std::array<double, 5> minus{}, plus{};
        for (int k = -2; k <= 2; ++k) {
            U d = v[i + k * side] - b;
            minus[k + 2] = (lp * d.a - d.q) / (2 * c);
            plus[k + 2] = (d.q - lm * d.a) / (2 * c);
        }
        auto x = weno(minus), y = weno(plus);
        auto combine = [&](double s, double t) { return U{s + t, lm * s + lp * t}; };
        Jet j{b + combine(x.v, y.v), side * combine(x.dx, y.dx), combine(x.dxx, y.dxx)};
        if (valid(j.v) && j.v.a >= .01 * b.a)
            return j;
    }
    // Plain minmod near a compression. Retain the existing generalized
    // minmod coefficient for the characteristic and short-stencil paths.
    U s = slope(v[i - 1], b, v[i + 1], m, compressive ? 1. : 1.3);
    return {b + (.5 * side) * s, s, {}};
}
inline U jacobian(U v, const Law &m, U d) {
    double c = m.c(v.a), u = v.u();
    return {d.q, (c * c - u * u) * d.a + 2 * u * d.q};
}
inline U hessian(U v, const Law &m, U d, U e) {
    double x = v.a / m.a0, u = v.u();
    double k = m.venous ? m.k / m.rho * (100 * std::pow(x, 10) - 2.25 * std::pow(x, -1.5))
                        : .25 * m.k / m.rho * std::sqrt(x);
    return {0., (k * d.a * e.a + 2 * (d.q - u * d.a) * (e.q - u * e.a)) / v.a};
}
// Local one-sided ADER3 Taylor predictor. t is elapsed time divided by dx.
// U_tt = F''(J U_x,U_x) + J [ F''(U_x,U_x) + J U_xx ].
inline U predict(Jet p, const Law &m, double t) {
    if (t == 0.)
        return p.v;
    U f = jacobian(p.v, m, p.dx);
    U g = hessian(p.v, m, f, p.dx) + jacobian(p.v, m, hessian(p.v, m, p.dx, p.dx) + jacobian(p.v, m, p.dxx));
    return p.v - t * f + (.5 * t * t) * g;
}
} // namespace eon::cardio1d::shockfv
