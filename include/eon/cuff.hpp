#ifndef EON_CUFF_MODEL_HPP
#define EON_CUFF_MODEL_HPP
#include "DeviceMath.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::cuff {

// Both modules use seconds, gauge mmHg and mL at this interface.
constexpr double pa_per_mmhg = 133.322;

struct Protocol {
    double start_s, inflate_s, hold_s, deflate_s, peak_mmhg, air_ml = 0;

    double end() const { return start_s + inflate_s + hold_s + deflate_s; }

    void validate() const {
        if (!(start_s >= 0 && inflate_s > 0 && hold_s >= 0 && deflate_s > 0 &&
              peak_mmhg >= 0 && air_ml >= 0 && std::isfinite(end()) &&
              std::isfinite(peak_mmhg) && std::isfinite(air_ml)))
            throw std::invalid_argument("Invalid cuff timing, peak pressure or air volume");
    }

    double command(double time) const {
        if (!std::isfinite(time)) throw std::invalid_argument("Invalid cuff time");
        if (time <= start_s || time >= end()) return 0;
        const double age = time - start_s;
        if (age < inflate_s) return peak_mmhg * (age / inflate_s);
        if (age <= inflate_s + hold_s) return peak_mmhg;
        return peak_mmhg * std::min(1., (end() - time) / deflate_s);
    }

    // Vented when off. With air_ml > 0, the command specifies gas content
    // at reference volume. Positive blood displacement reduces the free air.
    double pressure(double time, double displacement_ml) const {
        const double p = command(time);
        if (air_ml == 0 || p == 0) return p;
        if (!std::isfinite(displacement_ml) || displacement_ml >= air_ml)
            throw std::domain_error("Invalid free air volume in cuff");
        const double gauge = p + (760. + p) * (displacement_ml / (air_ml - displacement_ml));
        if (!std::isfinite(gauge)) throw std::domain_error("Cuff pressure overflow");
        return std::max(0., gauge);
    }
};

// Babbs (2012), doi:10.1186/1475-925X-11-56, Eq. 4.
// Ratio is V/V0 in a lumped segment or A/A0 at fixed axial length.
struct Wall {
    double a, b, transmission; // 1/mmHg, 1/mmHg, dimensionless

    EON1D_HD double limit() const { return 1. + a/b; }

    void validate() const {
        if (!(a > 0 && b > 0 && std::isfinite(a) && std::isfinite(b) &&
              std::isfinite(limit()) && limit() > 1 && transmission >= 0 && transmission <= 1))
            throw std::invalid_argument("Invalid cuff wall parameters or transmission");
    }

    EON1D_HD double ratio(double ptm) const {
        return ptm <= 0 ? std::exp(a * ptm) : 1. - (a/b) * std::expm1(-b * ptm);
    }

    EON1D_HD double pressure(double r) const {
        return r <= 1 ? std::log(r)/a : -std::log1p(-(r-1.) * (b/a))/b;
    }

    EON1D_HD double derivative(double r) const {
        return r <= 1 ? 1./(a*r) : 1./(a-b*(r-1.));
    }
};

} // namespace eon::cuff
#endif
