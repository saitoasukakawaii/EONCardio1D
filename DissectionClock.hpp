#pragma once
#include <cmath>
#include <stdexcept>

namespace eon::cardio1d::dissection::detail {

// Use the elapsed time on the absolute clock for *all* updates, including
// the two boundary fluxes and the wall and opening histories. At late beats
// fl(t+cap)-t can differ from cap by many ulps of the small time step.
// Round the endpoint toward t if necessary to respect the hard CFL/user cap.
inline double clockStep(double t, double cap) {
    const double end=t+cap;
    const double dt=end-t;
    const double elapsed=dt<=cap ? dt : std::nextafter(end,t)-t;
    if (!(elapsed>0. && elapsed<=cap) || !std::isfinite(end))
        throw std::runtime_error("dissection: no representable time step within cap");
    return elapsed;
}

} // namespace eon::cardio1d::dissection::detail
