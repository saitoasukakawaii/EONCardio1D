#pragma once
#include "DeviceMath.h"

#include <cmath>

namespace hll {
struct Flux {
    double area;
    double momentum;
};

// For A > 0, write y = c(A)^2 = K sqrt(A), x = c(Ah)^2.
// Factoring the divided difference of Phi = 2 A y / 3 avoids subtracting
// nearly equal values when Ah approaches A on the shock branch.
EON1D_HD inline double shockSpeed(double x, double y) {
    return (x / y) * std::sqrt((2.0 / 3.0) * (x + y * (y / (x + y))));
}

// Both states share the material properties of this interior face.
EON1D_HD inline Flux evaluateWithK(double al, double ql, double ar, double qr, double k) {
    const double ul = ql / al, ur = qr / ar;
    const double yl = k * std::sqrt(al), yr = k * std::sqrt(ar);
    const double cl = std::sqrt(yl), cr = std::sqrt(yr);
    const double ch = 0.5 * (cl + cr) - 0.125 * (ur - ul);
    const double x = ch * ch;
    const double sl = ul - (x > yl ? shockSpeed(x, yl) : cl);
    const double sr = ur + (x > yr ? shockSpeed(x, yr) : cr);
    const double fl = ql * ul + (2.0 / 3.0) * al * yl;
    const double fr = qr * ur + (2.0 / 3.0) * ar * yr;
    // Use a safe denominator for lanes where the middle flux is not selected.
    const double inv = 1.0 / ((sl < 0.0 && sr >= 0.0) ? sr - sl : 1.0);
    const double fa = (sr * ql - sl * qr + sl * sr * (ar - al)) * inv;
    const double fq = (sr * fl - sl * fr + sl * sr * (qr - ql)) * inv;
    return {sl >= 0.0 ? ql : (sr >= 0.0 ? fa : qr),
            sl >= 0.0 ? fl : (sr >= 0.0 ? fq : fr)};
}

EON1D_HD inline Flux evaluate(double al, double ql, double ar, double qr,
                             double a0, double beta, double rho) {
    return evaluateWithK(al,ql,ar,qr,beta/(2.0*rho*std::sqrt(a0)));
}
} // namespace hll
