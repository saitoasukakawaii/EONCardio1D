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
// IMEX SSP2(2,2,2). Explicit stages use Heun's tableau. Implicit
// stages have diagonal gamma and a21=1-2*gamma, both weights are 1/2.
struct SDIRKLoad {
    static constexpr double gamma = .2928932188134524756;
    std::array<WKStep, 2> stage{};
    double next = 0., work = 0., loss = 0., energyChange = 0.;
    U solve(int j, U inside, const Law &m, double dt, double r1, double r2, double cc, double pd, double pc) {
        const double seed = j ? pc + ((1. - 2. * gamma) / gamma) * (stage[0].pc - pc) : pc;
        stage[j] = implicitWK(inside, m, gamma * dt, r1, r2, cc, pd, seed);
        if (j) {
            const auto &x = stage[0], &y = stage[1];
            const double d1 = (x.pc - pc) / gamma, d2 = (y.pc - seed) / gamma;
            next = pc + .5 * (d1 + d2);
            work = .5 * dt * ((x.pressure - pd) * x.trace.q + (y.pressure - pd) * y.trace.q);
            loss = .5 * dt *
                       (r1 * (x.trace.q * x.trace.q + y.trace.q * y.trace.q) +
                        r2 * (x.distalFlow * x.distalFlow + y.distalFlow * y.distalFlow)) +
                   .5 * cc * (gamma - .25) * (d1 - d2) * (d1 - d2);
            energyChange = .5 * cc * (next - pc) * ((next - pd) + (pc - pd));
            if (!std::isfinite(next + work + loss + energyChange))
                throw std::domain_error("nonfinite SDIRK load");
        }
        return stage[j].trace;
    }
};
} // namespace eon::cardio1d::shockfv
