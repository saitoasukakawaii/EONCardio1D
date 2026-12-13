#include "VeinLaw.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void close(double value, long double expected, long double tol, const char* label) {
    if (!std::isfinite(value) || std::abs(value-expected) > tol*std::max(1.L,std::abs(expected))) {
        std::cerr << label << " " << value << " expected " << expected << '\n';
        throw std::runtime_error(label);
    }
}

// Independent composite Simpson reference for integral(c/A dA).
long double referenceIntegral(long double ratio, long double k, long double rho) {
    constexpr int n = 4096;
    const long double h = std::log(ratio)/n;
    long double sum = 0;
    for (int i=0; i<=n; ++i) {
        const long double z = h*i;
        const long double f = std::sqrt(k/rho*(10*std::exp(10*z) + 1.5L*std::exp(-1.5L*z)));
        sum += (i == 0 || i == n ? 1 : i%2 ? 4 : 2)*f;
    }
    return h*sum/3;
}
}

int main() try {
    constexpr double a0 = 2.8274e-5, k = 33.3333, rho = 1050.0;
    close(vein::stiffness(300000.0, 0.5, 0.1), 100.L/3, 2e-15, "K");
    close(vein::pressure(a0,a0,k), 0, 0, "equilibrium");
    // Spilimbergo et al. Tables 1 and 2, Test 3, left and right states.
    close(1333.22 + vein::pressure(0.9*1.1e-4,1.1e-4,5), 1329.1073224594475L, 1e-14, "left p");
    close(666.61 + vein::pressure(1.6*1.3e-4,1.3e-4,50), 6139.462844659937L, 1e-14, "right p");
    close(vein::speed(0.9*1.1e-4,1.1e-4,5,rho), 0.15801755965286426L, 1e-14, "left c");
    close(vein::speed(1.6*1.3e-4,1.3e-4,50,rho), 7.238300203654112L, 1e-14, "right c");

    for (double r : {1e-4, 0.05, 0.25, 0.65, 0.9, 0.9999999, 1., 1.0000001, 1.6, 3., 10.}) {
        const double a = r*a0;
        const long double x = static_cast<long double>(a)/a0;
        const long double pos = std::pow(x,10.L), neg = std::pow(x,-1.5L);
        const double p = vein::pressure(a,a0,k);
        close(p, k*(pos-neg), 2e-13, "transmural pressure");
        close(vein::ratioFromPressure(p/k)/r, 1, 4e-14, "pressure inverse");
        const double c = vein::speed(a,a0,k,rho);
        close(vein::dpda(a,a0,k), k/a*(10*pos+1.5L*neg), 6e-14, "dp/dA");
        close(c*c, a/rho*vein::dpda(a,a0,k), 5e-14, "c squared");
        const double h = 1e-6*a;
        auto derivative = [&](auto f) { return (f(a+h,a0,k,rho) - f(a-h,a0,k,rho))/(2*h); };
        close(derivative(vein::speed), vein::dcda(a,a0,k,rho), 1e-8, "dc/dA");
        close(derivative(vein::phi), c*c, 1e-8, "dPhi/dA");
        const double integral = vein::invariant(a,a0,k,rho);
        close(integral, referenceIntegral(x,k,rho), 3e-12, "characteristic integral");
        close(derivative(vein::invariant), c/a, 1e-8, "dI/dA");
        close(vein::areaFromInvariant(integral,a0,k,rho)/a, 1, 5e-14, "characteristic inverse");
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
