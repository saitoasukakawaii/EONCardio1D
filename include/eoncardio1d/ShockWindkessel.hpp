#pragma once
#include "ShockFlux.hpp"

namespace eon::cardio1d::shockfv {

struct WKStep {
    U trace;
    double oldPc, pc, distalFlow, pressure, work, dissipation, energyChange;
    double pressureResidual;
};

// Backward Euler on the capacitor, eliminating Pc before solving the
// nonlinear boundary Riemann problem. Q is positive out of the tube.
inline WKStep implicitWK(U inside, const Law &m, double h, double r1, double r2, double cc, double pd,
                         double pc) {
    if (!(h > 0 && r1 > 0 && r2 > 0 && cc > 0 && valid(inside) && std::isfinite(r1 + r2 + cc + h + pd + pc)))
        throw std::invalid_argument("invalid implicit WK data");
    const double b = h / (cc + h / r2);
    const double intercept = pc + (pd - pc) * (b / r2);
    const double z = r1 + b;
    if (!std::isfinite(intercept + z))
        throw std::domain_error("nonfinite WK impedance");
    // The admissible wave travels from the boundary into the tube.
    jrs::Ray ray{
        {m.venous ? jrs::Law::vein : jrs::Law::artery, m.a0, m.k, m.rho, m.pe}, inside.a, -inside.u()};
    jrs::Curve curve(ray);
    auto residual = [&](const jrs::Trace &f) { return m.p(f.area) + z * f.q - intercept; };
    auto l = curve.limitingTrace();
    // Below the stationary shock (or sonic) threshold there is no
    // pressure-continuous RCR solution on the outgoing wave curve.
    const double tol = 1.e-8 + 1.e-13 * std::abs(intercept);
    if (residual(l) > tol)
        throw std::domain_error("WK load below admissible Riemann branch");
    auto r = curve.at(std::max(inside.a, l.area));
    for (int k = 0; residual(r) < 0.; ++k) {
        if (k == 60)
            throw std::domain_error("WK pressure root not bracketed");
        r = curve.at(1.5 * r.area);
    }
    auto x = r;
    for (int k = 0; k < 72; ++k) {
        if (std::abs(residual(x)) <= tol)
            break;
        if (residual(x) > 0)
            r = x;
        else
            l = x;
        x = curve.at(.5 * (l.area + r.area));
    }
    if (std::abs(residual(x)) > tol)
        throw std::domain_error("WK pressure closure failed");
    curve.audit(x);
    const double q = -x.q, p = m.p(x.area);
    const double next = intercept + b * q, d = next - pc, out = (next - pd) / r2;
    const double loss = h * (r1 * q * q + r2 * out * out) + .5 * cc * d * d;
    const double delta = .5 * cc * d * ((next - pd) + (pc - pd));
    const double work = h * (p - pd) * q;
    if (!std::isfinite(work + delta + loss + next + out))
        throw std::domain_error("nonfinite WK energy");
    return {{x.area, q}, pc, next, out, p, work, loss, delta, p - next - r1 * q};
}
} // namespace eon::cardio1d::shockfv
