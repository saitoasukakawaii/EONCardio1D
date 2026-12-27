#pragma once
#include "DeviceMath.h"
#include <eon/cuff.hpp>

namespace eon::cardio1d {

// SI adapter for the common exponential law. All primitives vanish at A0.
// The lower branch has constant wave speed, so c cannot be inverted for A.
struct CuffLaw {
    cuff::Wall wall{};

    EON1D_HD double pressure(double area, double area0) const {
        return cuff::pa_per_mmhg * wall.pressure(area/area0);
    }
    EON1D_HD double area(double ptm, double area0) const {
        return area0 * wall.ratio(ptm/cuff::pa_per_mmhg);
    }
    EON1D_HD double dpda(double area, double area0) const {
        return cuff::pa_per_mmhg * wall.derivative(area/area0)/area0;
    }
    EON1D_HD double speed(double area, double area0, double rho) const {
        if (area <= area0) return std::sqrt(cuff::pa_per_mmhg/(rho*wall.a));
        return std::sqrt(area * dpda(area,area0)/rho);
    }
    double dcda(double area, double area0, double rho) const {
        if (area <= area0) return 0;
        return 0.5 * speed(area,area0,rho) * wall.limit() /
               (area * (wall.limit()-area/area0));
    }
    // Integral of c/A dA used by the junction equations.
    double invariant(double area, double area0, double rho) const {
        const double r = area/area0, scale = cuff::pa_per_mmhg/rho;
        if (r <= 1) return std::sqrt(scale/wall.a)*std::log(r);
        return 2*std::sqrt(scale/wall.b) *
            (std::asin(std::sqrt(r/wall.limit())) - std::asin(std::sqrt(1./wall.limit())));
    }
    // Integral of (A/rho) dp, with the same constant at both faces.
    EON1D_HD double phi(double area, double area0, double rho) const {
        const double r = area/area0, scale = area0*cuff::pa_per_mmhg/rho;
        if (r <= 1) return scale*(r-1.)/wall.a;
        return scale*(wall.limit()*wall.pressure(r) - (r-1.)/wall.b);
    }
};

} // namespace eon::cardio1d
