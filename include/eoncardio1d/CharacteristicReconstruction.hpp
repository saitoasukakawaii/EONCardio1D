#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

namespace eon::cardio1d::characteristic {

// In a scalar Hancock update the outgoing trace is the cell mean plus
// sign(lambda)*(1-|nu|)*increment/2. Interpolate the primitive on the six
// faces of a five-cell stencil, then cancel (1-|nu|) analytically. This is
// the unlimited CSL5 average in Tanaka et al. (2017), Eqs. 29-34. The
// factored form remains regular at a Courant number of zero or one.
template<class S>
inline S sweptIncrement(S ll, S l, S r, S rr, S offset) {
    const S mid = .5*(l+r), curvature = r-l;
    return mid + offset*curvature/3. + (offset*offset-2.25)*
           ((.5*(ll+rr)-mid)/12. + offset*((rr-ll)-3.*curvature)/60.);
}

// Write the bounds as a continuous clamp so the primal and the
// directional evaluator use exactly the same limiter at zero and at ties.
template<class S> inline S lower(S a, S b) {
    if constexpr (std::is_same_v<S,double>) return std::min(a,b);
    else return S::minimum(a,b);
}
template<class S> inline S upper(S a, S b) {
    if constexpr (std::is_same_v<S,double>) return std::max(a,b);
    else return -lower(-a,-b);
}
template<class S> inline S clip(S s, S low, S high) {
    return lower(high,upper(low,s));
}

template<class S>
inline S limitedIncrement(S ll, S l, S r, S rr, S offset) {
    const S s = sweptIncrement(ll,l,r,rr,offset);
    S low = 2.*lower(S(0.),upper(l,r)), high = 2.*upper(S(0.),lower(l,r));
    if constexpr (std::is_same_v<S,double>) {
        if (low<=s && s<=high) return s;
    }
    // Relax the MC bounds only where three curvatures are consistent.
    // Apply the Suresh-Huynh M4 test to the extreme magnitudes. The
    // one-sided cap and 1.25*3/2 factor follow Sekora & Colella, Eq. 49.
    const S lo = lower(r-l,lower(l-ll,rr-r)), hi = upper(r-l,upper(l-ll,rr-r));
    const S convex = 1.875*upper(S(0.),lower(lo,4.*lo-hi));
    const S concave = 1.875*upper(S(0.),lower(-hi,lo-4.*hi));
    const S left = 2.*upper(l,-l), right = 2.*upper(r,-r);
    low = lower(low,-upper(lower(convex,left),lower(concave,right)));
    high = upper(high,upper(lower(convex,right),lower(concave,left)));
    return clip(s,low,high);
}

// difference(j) is field[j] - field[j-1]. Never read outside this vessel.
// The two end cells have one-sided slopes. Keep a zero slope if the first
// two interior differences disagree, or the vessel has fewer than 3 cells.
template<class S, class Difference>
inline S increment(std::size_t i, std::size_t cells, S offset, Difference difference) {
    if (cells < 3) return S(0.);
    if (i == 0 || i+1 == cells) {
        const S a = difference(i == 0 ? 1 : i);
        const S b = 2.*difference(i == 0 ? 2 : i-1);
        return clip(a,lower(S(0.),b),upper(S(0.),b));
    }
    const S l = difference(i), r = difference(i+1);
    if (i == 1 || i+2 == cells)
        return clip(.5*(l+r),2.*lower(S(0.),upper(l,r)),2.*upper(S(0.),lower(l,r)));
    return limitedIncrement(difference(i-1),l,r,difference(i+2),offset);
}

template<class S> struct Increments { S field, flow; };

// Freeze the two left eigenvectors at the target cell. For pressure
// reconstruction dA = areaPerField * dp, otherwise the factor is one.
// Freeze only the interpolation. The predictor, HLL and sources remain
// nonlinear and a fifth-order result for the system is not implied.
template<class S, class Difference>
inline Increments<S> project(std::size_t i, std::size_t cells, S velocity, S wave,
                             S areaPerField, S dtOverDx, Difference differences) {
    const S plus = velocity+wave, minus = velocity-wave;
    const auto slope = [&](S other, S offset) {
        return increment(i,cells,offset,[&](std::size_t j) {
            const auto d = differences(j);
            return d.flow - other*(areaPerField*d.field);
        });
    };
    const S p = slope(minus,.5-plus*dtOverDx)/(2.*wave);
    const S m = -slope(plus,-.5-minus*dtOverDx)/(2.*wave);
    return {(p+m)/areaPerField,plus*p+minus*m};
}

} // namespace eon::cardio1d::characteristic
