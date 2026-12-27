#pragma once
#include <cmath>
#include <span>
#include <stdexcept>
#include <type_traits>

namespace eon::cardio1d::kelvin_voigt {

// Frozen viscous pressure at the nearest internal face. The harmonic
// conductance uses the same two half-cell resistances as the implicit
// diffusion operator. This explicit approximation is optional at ports.
template<class Scalar, class Root>
Scalar gradientPressure(std::span<const Scalar> area, std::span<const Scalar> flow,
                        std::span<const double> a0, std::span<const double> cv,
                        double dx, double rho, bool right, Root root) {
    if (area.size()<2 || flow.size()!=area.size() || a0.size()!=area.size() ||
        cv.size()!=area.size() || !(dx>0.) || !(rho>0.))
        throw std::invalid_argument("invalid Kelvin-Voigt endpoint fields");
    const std::size_t i = right ? area.size()-2 : 0;
    const auto resistance = root(area[i]*a0[i])/cv[i]+root(area[i+1]*a0[i+1])/cv[i+1];
    const auto pressure = (-2.*rho/resistance)*(flow[i+1]-flow[i])/dx;
    if constexpr(std::is_same_v<Scalar,double>) {
        if (!(resistance>0.) || !std::isfinite(resistance) || !std::isfinite(pressure))
            throw std::domain_error("invalid Kelvin-Voigt end pressure");
    }
    return pressure;
}

// The two boundary tractions enter the right hand side with opposite
// orientation. Interior fluxes are handled by diffuse() below.
template<class Scalar>
void applyEndPressure(std::span<const Scalar> area, std::span<Scalar> flow,
                      double dx, double rho, Scalar dt, Scalar left, Scalar right) {
    if (area.size()<2 || area.size()!=flow.size() || !(dx>0.) || !(rho>0.))
        throw std::invalid_argument("invalid Kelvin-Voigt pressure flux");
    flow.front() = flow.front()+dt/dx*area.front()*left/rho;
    flow.back() = flow.back()-dt/dx*area.back()*right/rho;
}

// Alastruey et al. (2011), Eq. (5) and the viscous velocity flux following it.
// Cv = Gamma / (rho sqrt(A0)). Freeze the post-transport area during this
// implicit substep. Each internal face has a single viscous flux, with
// harmonic averaging across the two half cells. The end fluxes vanish
// unless the caller has applied their contribution to the RHS.
//
// With w_i = 1/A_i and k_i = Cv_i / sqrt(A0_i A_i), backward Euler gives
//   w_i (Q_i - Q*_i) = b_right (Q_{i+1} - Q_i) - b_left (Q_i - Q_{i-1})
//   b_face = dt/dx^2 * 2 / (1/k_left + 1/k_right).
// Eliminate from the left in weighted-mean form. This avoids subtracting
// two O(b) terms to recover an O(w) pivot in the stiff limit. The shadow
// tangent uses this same kernel with directional scalars and their sqrt.
template<class Scalar, class Root>
void diffuse(std::span<const Scalar> area, std::span<Scalar> flow,
             std::span<const double> a0, std::span<const double> cv,
             double dx, Scalar dt, std::span<Scalar> weight, Root root) {
    const auto n=area.size();
    if(n<2 || flow.size()!=n || a0.size()!=n || cv.size()!=n || weight.size()<n)
        throw std::invalid_argument("Kelvin-Voigt diffusion field size");
    auto positive=[](Scalar x) {
        if constexpr(std::is_same_v<Scalar,double>) {
            if(!(x>0.) || !std::isfinite(x))
                throw std::domain_error("invalid Kelvin-Voigt area or coefficient");
        }
        return x;
    };
    auto inverseK=[&](std::size_t i) {
        return positive(root(positive(area[i])*a0[i])/cv[i]);
    };
    const auto factor=positive(2.*dt/positive(dx)/dx);
    auto left=inverseK(0);
    auto pivot=positive(1./area[0]);
    for(std::size_t i=1; i<n; ++i) {
        const auto right=inverseK(i);
        const auto face=positive(factor/(left+right));
        const auto alpha=face/positive(pivot+face);
        weight[i-1]=alpha;
        const auto link=pivot*alpha;
        pivot=positive(1./area[i]+link);
        flow[i]=flow[i]+(link/pivot)*(flow[i-1]-flow[i]);
        left=right;
    }
    for(std::size_t i=n-1; i-->0;)
        flow[i]=flow[i]+weight[i]*(flow[i+1]-flow[i]);
}

} // namespace eon::cardio1d::kelvin_voigt
