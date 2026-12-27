#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d {

namespace clock_detail {
// Absolute times have a coarser spacing than a small step obtained by
// subtracting them. Account for that spacing in an integer-count decision,
// never by skipping an endpoint or accepting a non-advancing time.
inline double resolution(double begin,double end) {
    return 4.*std::numeric_limits<double>::epsilon()*std::max(std::abs(begin),std::abs(end));
}
} // namespace clock_detail

// Minimum equal subdivision count for the actual two representable clocks.
// The caller must check each actual substep against its own local limit.
inline std::size_t windowSubsteps(double begin, double end, double limit,
                                  std::size_t maximum=10000) {
    if (!std::isfinite(begin) || !std::isfinite(end) || !(end>begin) ||
        !std::isfinite(limit) || !(limit>0.) || !maximum)
        throw std::invalid_argument("invalid window subdivision controls");
    const long double span=static_cast<long double>(end)-begin;
    if (span<=limit) return 1;
    const long double ratio=span/limit;
    const long double whole=std::floor(ratio);
    const double tol=std::min(.25*limit,clock_detail::resolution(begin,end));
    const long double count=whole>=1. && span-whole*limit<=tol ? whole : std::ceil(ratio);
    if (!std::isfinite(count) || count<1. || count>maximum || count>0x1p53L)
        throw std::runtime_error("window subdivision limit exceeded");
    return static_cast<std::size_t>(count);
}

// Return the next duration with a fixed phase endpoint and a possibly
// changing local cap. Anchor integral subdivisions at the *target* so that
// repeated clock additions cannot create a final step of a few ulps. For
// non-integral ratios distribute the remainder over the available steps.
inline double stepToPhase(double time, double target, double limit) {
    const auto n=windowSubsteps(time,target,limit,std::numeric_limits<std::size_t>::max());
    double next=target;
    if (n>1) {
        const long double span=static_cast<long double>(target)-time;
        const long double width=static_cast<long double>(n)*limit;
        const double tolerance=std::min(.25*limit,clock_detail::resolution(time,target));
        next=std::abs(span-width)<=tolerance ?
            std::fma(1.-static_cast<double>(n),limit,target) :
            static_cast<double>(static_cast<long double>(time)+span/n);
    }
    const double dt=next-time;
    if (!(dt>0.) || !std::isfinite(dt) || time+dt!=next || next>target ||
        dt>limit+clock_detail::resolution(time,target) || (n>1 && next==target))
        throw std::runtime_error("phase grid is not representable");
    return dt;
}
} // namespace eon::cardio1d
