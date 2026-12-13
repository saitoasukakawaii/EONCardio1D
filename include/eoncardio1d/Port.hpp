#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace eon::cardio1d {
// SI units. Flow is positive OUT of the 1D domain at either end.
enum class End { inlet, outlet };
enum class Control { pressure, outflow };
struct PortCommand { std::size_t node; Control control; double value; };
struct PortSample {
    double area, pressure, outflow, waveSpeed;
    double dPressureDOutflow; // local characteristic tangent, not a global Jacobian
};
inline double axialSign(End end) { return end == End::inlet ? -1.0 : 1.0; }
// Conversion helpers for EONCardio0D (mmHg, mL, s). No implicit conversion.
inline constexpr double pascalsPerMmHg = 133.322387415;
inline constexpr double pressureToSI(double mmHg) { return mmHg*pascalsPerMmHg; }
inline constexpr double pressureToMmHg(double pa) { return pa/pascalsPerMmHg; }
inline constexpr double flowToSI(double mlPerSecond) { return mlPerSecond*1e-6; }
inline constexpr double flowToMlPerSecond(double cubicMetresPerSecond) { return cubicMetresPerSecond*1e6; }


// w = outward velocity + I(A), I'(A) = c(A)/A.
// Keep the outgoing characteristic from the reconstructed interior face.
// All laws refer to that face, including its external/reference pressure.
template<class Invariant, class Speed, class Pressure, class AreaFromPressure>
PortSample solvePort(End end, Control control, double value, double interiorArea,
                     double interiorAxialFlow, double rho, Invariant invariant,
                     Speed speed, Pressure pressure, AreaFromPressure inverse) {
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    if (!positive(interiorArea) || !positive(rho) || !std::isfinite(value) ||
        !std::isfinite(interiorAxialFlow))
        throw std::invalid_argument("invalid port input");
    const double u0 = axialSign(end)*interiorAxialFlow/interiorArea;
    const double c0 = speed(interiorArea);
    const double w = u0 + invariant(interiorArea);
    if (!positive(c0) || !std::isfinite(w) || std::abs(u0) >= c0)
        throw std::runtime_error("port interior is not subcritical");
    double a = interiorArea, q = 0;
    if (control == Control::pressure) {
        a = inverse(value);
        if (!positive(a) || !std::isfinite(pressure(a)) ||
            std::abs(pressure(a)-value) > 1e-8*std::max(1.0,std::abs(value)))
            throw std::runtime_error("pressure outside invertible wall-law branch");
        q = a*(w-invariant(a));
    } else if (control == Control::outflow) {
        q = value;
        bool converged = false;
        // Solve Q(A)=A*(w-I(A)) on the connected subcritical branch.
        // Unlike q/A+I(A)=w, the starting guess A0 is always admissible,
        // even if the commanded reverse flow would be supercritical at A0.
        for (int i=0; i<100; ++i) {
            const double u = w-invariant(a), c = speed(a), f = a*u-q;
            if (!positive(c) || !std::isfinite(f) || std::abs(u) >= c)
                throw std::runtime_error("flow command left subcritical branch");
            const double tol = 1e-12*std::max(std::abs(q),a*c);
            if (std::abs(f) <= tol) { converged = true; break; }
            const double dz = std::clamp(f/(a*(c-u)), -0.5, 0.5);
            bool accepted = false;
            for (int j=0; j<40; ++j) {
                const double candidate = a*std::exp(std::ldexp(dz,-j));
                if (!positive(candidate) || candidate==a) continue;
                const double uc = w-invariant(candidate), cc = speed(candidate);
                const double fc = candidate*uc-q;
                // Check the intermediate area as well as the trial endpoint.
                const double mid = std::sqrt(a)*std::sqrt(candidate);
                const double um = w-invariant(mid), cm = speed(mid);
                if (positive(cm) && std::abs(um)<cm && positive(cc) &&
                    std::abs(uc)<cc && std::isfinite(fc) && std::abs(fc)<std::abs(f)) {
                    a = candidate; accepted = true; break;
                }
            }
            if (!accepted) throw std::runtime_error("port Newton line search failed");
        }
        if (!converged) throw std::runtime_error("port Newton did not converge");
    } else throw std::invalid_argument("unknown port control");
    const double c = speed(a), p = pressure(a), u = q/a;
    const double tangent = -rho*c*c/(a*(c-u));
    if (!positive(a) || !positive(c) || !std::isfinite(p) || !std::isfinite(q) ||
        std::abs(u)>=c || !std::isfinite(tangent))
        throw std::runtime_error("invalid port state");
    return {a,p,q,c,tangent};
}
} // namespace eon::cardio1d
