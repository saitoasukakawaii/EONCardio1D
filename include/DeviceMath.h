#pragma once

#include <cmath>

#if defined(__CUDACC__) || defined(__CUDA__)
#define EON1D_HD __host__ __device__
#else
#define EON1D_HD
#endif

namespace eon::cardio1d::arterial {

EON1D_HD inline double speed(double a, double a0, double beta, double rho) {
    return std::sqrt(beta*std::sqrt(a/a0)/2./rho);
}

EON1D_HD inline double areaFromSpeed(double c, double a0, double beta, double rho) {
    return 4*a0*std::pow(c, 4.) * std::pow(rho/beta, 2.);
}

EON1D_HD inline double phi(double a, double a0, double beta, double rho) {
    return beta * std::pow(a, 1.5) / 3. / rho / std::sqrt(a0);
}

} // namespace eon::cardio1d::arterial
