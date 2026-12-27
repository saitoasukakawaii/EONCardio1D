#pragma once
#include "DeviceMath.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

// Spilimbergo, Toro & Müller (2021), Eqs. (2.2)-(2.4), (2.10).
// SI units. A0 is the area at zero transmural pressure. K is in Pa.
namespace vein {
inline double stiffness(double E, double nu, double hOverR) {
    return E / (12.0 * (1.0 - nu * nu)) * hOverR * hOverR * hOverR;
}

struct Powers {
    double expanded, collapsed; // r^10, r^(-3/2)
    EON1D_HD explicit Powers(double r) {
        const double r2 = r * r;
        const double r5 = r2 * r2 * r;
        expanded = r5 * r5;
        collapsed = 1.0 / (r * std::sqrt(r));
    }
    EON1D_HD double psi() const { return expanded - collapsed; }
    EON1D_HD double slope() const { return 10.0 * expanded + 1.5 * collapsed; } // d(psi/K)/d(log r)
};

EON1D_HD inline double pressure(double a, double a0, double k) {
    return k * Powers(a/a0).psi();
}

inline double dpda(double a, double a0, double k) {
    return k * Powers(a/a0).slope() / a;
}

EON1D_HD inline double speed(double a, double a0, double k, double rho) {
    return std::sqrt(k / rho * Powers(a/a0).slope());
}

inline double dcda(double a, double a0, double k, double rho) {
    const Powers p(a/a0);
    return std::sqrt(k/rho / p.slope()) * (100.0*p.expanded - 2.25*p.collapsed) / (2.0*a);
}

// dPhi/dA = c^2 at fixed material properties. The same primitive must
// be used on interior faces, boundaries and in the geometry source.
EON1D_HD inline double phi(double a, double a0, double k, double rho) {
    const Powers p(a/a0);
    return k / rho * a * ((10.0/11.0)*p.expanded - 3.0*p.collapsed);
}

// Invert r^10 - r^(-3/2) = transmural/K. The neglected power is in
// (0,1] on either side of r=1, giving a tight bracket even in collapse.
EON1D_HD inline double ratioFromPressure(double target) {
    if (target == 0.0) return 1.0;
#ifdef __CUDA_ARCH__
    if (!isfinite(target)) return nan("");
#else
    if (!std::isfinite(target)) return std::numeric_limits<double>::quiet_NaN();
#endif
    double lo, hi;
    if (target > 0.0) {
        lo = target <= 1.0 ? 1.0 : std::pow(target, 0.1);
        hi = std::pow(1.0 + target, 0.1);
    } else {
        lo = std::pow(1.0 - target, -2.0/3.0);
        hi = target >= -1.0 ? 1.0 : std::pow(-target, -2.0/3.0);
    }
    double r = hi;
    for (int j = 0; j < 56; ++j) {
        const Powers p(r);
        const double f = p.psi() - target;
        if (f > 0.0) hi = r;
        else lo = r;
        const double d = f / p.slope();
        if (std::abs(d) <= 4.0 * DBL_EPSILON) return r;
        const double next = r * (1.0 - d);
        r = next > lo && next < hi ? next : 0.5*(lo + hi);
        if (r == lo || r == hi) break;
    }
    return r;
}

// Eqs. (3.5)-(3.6): I(A) = integral from A0 to A of c(s)/s ds.
// In log-area coordinates the integrand is smooth, including for A << A0.
// Eight-point Gauss-Legendre on short panels, with no dynamic allocation.
inline double integral(double logRatio) {
    if (!std::isfinite(logRatio)) return std::numeric_limits<double>::quiet_NaN();
    if (logRatio == 0.0) return 0.0;
    constexpr double x[] = {0.1834346424956498, 0.5255324099163290,
                            0.7966664774136267, 0.9602898564975363};
    constexpr double w[] = {0.3626837833783620, 0.3137066458778873,
                            0.2223810344533745, 0.1012285362903763};
    const int n = static_cast<int>(std::ceil(8.0 * std::abs(logRatio)));
    const double half = logRatio / (2*n);
    const auto integrand = [](double z) { return std::sqrt(Powers(std::exp(z)).slope()); };
    double result = 0.0;
    for (int j = 0; j < n; ++j) {
        const double mid = (2*j + 1)*half;
        for (int i = 0; i < 4; ++i)
            result += w[i]*(integrand(mid-half*x[i]) + integrand(mid+half*x[i]));
    }
    return half * result;
}

inline double invariant(double a, double a0, double k, double rho) {
    return std::sqrt(k/rho) * integral(std::log(a/a0));
}

// I is strictly increasing even where c(A) changes direction. Bounds
// follow from integrating just the larger power on each half-line.
inline double areaFromInvariant(double value, double a0, double k, double rho) {
    if (value == 0.0) return a0;
    const double target = value / std::sqrt(k/rho);
    if (!std::isfinite(target)) return std::numeric_limits<double>::quiet_NaN();
    double lo = target > 0 ? 0.0 : -std::log1p(-0.75*target/std::sqrt(1.5))/0.75;
    double hi = target < 0 ? 0.0 : std::log1p(5.0*target/std::sqrt(10.0))/5.0;
    double z = target > 0 ? hi : lo;
    for (int j = 0; j < 60; ++j) {
        const double f = integral(z) - target;
        const double step = f/std::sqrt(Powers(std::exp(z)).slope());
        if (std::abs(step) <= 4.0*std::numeric_limits<double>::epsilon()) break;
        if (f > 0) hi = z;
        else lo = z;
        const double next = z - step;
        z = next > lo && next < hi ? next : 0.5*(lo+hi);
        if (z == lo || z == hi) break;
    }
    return a0*std::exp(z);
}
} // namespace vein
