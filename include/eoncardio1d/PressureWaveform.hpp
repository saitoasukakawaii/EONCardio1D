#pragma once
#include "Multiport.hpp"

namespace eon::cardio1d {
// Pressure in Pa: p(s)=center+amplitude*s, s in [-1,1]. The coefficients
// are private to a macro-window; no continuity of slope across windows is
// assumed. Both domains use the SAME fixed equal substep grid and midpoint s.
struct PressureWaveform {
    Vector center, amplitude;
    void validate(std::size_t n) const {
        finiteVector(center,n); finiteVector(amplitude,n);
        for(std::size_t k=0;k<n;++k)
            if(!std::isfinite(center[k]+amplitude[k])||!std::isfinite(center[k]-amplitude[k]))
                throw std::invalid_argument("nonfinite pressure waveform endpoint");
    }
    double at(std::size_t k,double s) const {return center.at(k)+amplitude.at(k)*s;}
};
inline double midpointCoordinate(std::size_t j,std::size_t n) {
    if(n<2||j>=n)throw std::invalid_argument("invalid shared waveform grid");
    return 2.*(static_cast<double>(j)+.5)/static_cast<double>(n)-1.;
}
inline double windowEndpoint(double start,double dt,std::size_t j,std::size_t n) {
    if(!n||j>n)throw std::invalid_argument("invalid window endpoint");
    return j==n?start+dt:start+dt*(static_cast<double>(j)/static_cast<double>(n));
}
inline std::size_t waveformSubsteps(double dt,double limit,std::size_t minimum=4,std::size_t maximum=10000) {
    if(!std::isfinite(dt)||dt<=0||!std::isfinite(limit)||limit<=0||minimum<2||minimum>maximum)
        throw std::invalid_argument("invalid waveform time controls");
    const double n=std::max(static_cast<double>(minimum),std::ceil(dt/limit));
    if(!std::isfinite(n)||n>static_cast<double>(maximum))throw std::runtime_error("waveform substep limit");
    return static_cast<std::size_t>(n);
}
} // namespace eon::cardio1d
