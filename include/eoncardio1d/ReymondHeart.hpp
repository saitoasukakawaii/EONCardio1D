#pragma once

#include "Reymond.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::cardio1d::reymond {

struct Ejection {
    Chamber state;
    double conductance; // -dQ_out/dP_root
};

// Eqs. 17–20, ideal inlet and outlet valves. First eliminate backward
// differentiation of chamber volume, k*(V - history)=Q_in-Q_out.
// The resulting isovolumic pressure is piecewise affine in Q_out.
// Solve (a-b*Q_out)*(1-kappa*Q_out)=p for the smaller nonnegative
// root. Rationalization avoids a cancellation as the outlet closes.
inline Ejection ejection(const Heart& h, double elastance, double k,
                         double history, double pressure) {
    if (!(elastance>0.) || !(k>0.) || !(pressure>0.) ||
        !(history>h.deadVolume) || !std::isfinite(pressure))
        throw std::domain_error("invalid Reymond ventricular state");
    const double a0=elastance*(history-h.deadVolume), b0=elastance/k;
    const auto solve=[&](bool filling) {
        const double ratio=filling ? b0/h.fillingResistance : 0.;
        const double a=(a0+ratio*h.fillingPressure)/(1.+ratio), b=b0/(1.+ratio);
        double q=0., g=0.;
        if (a>pressure) {
            const double d=b-h.kappa*a;
            const double disc=std::sqrt(d*d+4.*b*h.kappa*pressure);
            q=2.*(a-pressure)/(b+h.kappa*a+disc);
            g=1./disc;
        }
        const double pstar=a-b*q;
        const double qi=filling ? (h.fillingPressure-pstar)/h.fillingResistance : 0.;
        return Ejection{{history+(qi-q)/k,pstar,q,qi},g};
    };
    Ejection e=solve(false);
    if (e.state.isovolumicPressure<h.fillingPressure) e=solve(true);
    const auto& s=e.state;
    if (!(s.volume>h.deadVolume) || !(s.isovolumicPressure>0.) || !(s.filling>=0.) ||
        !(s.ejection>=0.) || !(e.conductance>=0.) || !std::isfinite(s.volume) ||
        !std::isfinite(e.conductance) || !std::isfinite(s.isovolumicPressure))
        throw std::domain_error("nonphysical Reymond chamber or valve");
    return e;
}

} // namespace eon::cardio1d::reymond
