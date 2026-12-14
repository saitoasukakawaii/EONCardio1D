#pragma once
#include <cmath>
#include <initializer_list>
#include <numbers>
#include <stdexcept>

namespace eon::cardio1d {
// SI units: radius/length (m), area (m^2), rho (kg/m^3), mu (Pa s).
// Keep the existing viscous, quadratic and inertial coefficient formulas.
struct StenosisCoefficients {
    double linear, quadratic, inertial;
};
inline double stenosisReferenceArea(double radius) {
    if(!std::isfinite(radius)||radius<=0.)
        throw std::invalid_argument("stenosis requires finite positive distal radius");
    const double a=std::numbers::pi*radius*radius;
    if(!std::isfinite(a)||a<=0.)throw std::invalid_argument("invalid stenosis reference area");
    return a;
}
inline double stenosisAreaFromReduction(double referenceArea,double reduction) {
    if(!std::isfinite(referenceArea)||referenceArea<=0.||!std::isfinite(reduction)||reduction<0.||reduction>=1.)
        throw std::invalid_argument("stenosis rate must be finite and in [0,1)");
    const double a=(1.-reduction)*referenceArea;
    if(!std::isfinite(a)||a<=0.)throw std::invalid_argument("invalid stenotic area");
    return a;
}
inline StenosisCoefficients stenosisCoefficients(double a0,double as,double length,double rho,double mu) {
    if(!std::isfinite(a0)||a0<=0.||!std::isfinite(as)||as<=0.||as>a0||
       !std::isfinite(length)||length<0.||!std::isfinite(rho)||rho<=0.||!std::isfinite(mu)||mu<0.)
        throw std::invalid_argument("invalid stenosis geometry or material (0 < As <= A0, Ls >= 0, rho > 0, mu >= 0)");
    const double ds=2.*std::sqrt(as/std::numbers::pi);
    const double kv=32.*(0.83*length+1.64*ds)/as;
    const StenosisCoefficients k{kv*mu*std::numbers::pi/4/as,
        std::pow(a0/as-1.,2)*1.52*rho/2/a0/a0,1.2*rho*length/a0};
    for(double v:{k.linear,k.quadratic,k.inertial})
        if(!std::isfinite(v)||v<0.)throw std::invalid_argument("invalid or overflowing stenosis coefficient");
    return k;
}
} // namespace eon::cardio1d
