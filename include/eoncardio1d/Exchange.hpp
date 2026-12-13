#pragma once
#include <cmath>
#include <initializer_list>
#include <stdexcept>
namespace eon::cardio1d {
// Dimension-neutral hydraulic exchange contract for a common macro-window.
// Units: s, m^3, Pa, J. Positive volume and pressure work leave the domain.
// This is STATIC pressure work, not total energy flux or FSI traction work.
struct PortWindowExchange {
    double startTime, endTime, outwardVolume, meanPressure, outwardPressureWork;
};
struct InterfaceBalance { double pressure, volume, pressureWork; };
inline InterfaceBalance compareExchange(const PortWindowExchange& a,const PortWindowExchange& b) {
    for(double x:{a.startTime,a.endTime,a.outwardVolume,a.meanPressure,a.outwardPressureWork,
                  b.startTime,b.endTime,b.outwardVolume,b.meanPressure,b.outwardPressureWork})
        if(!std::isfinite(x)) throw std::invalid_argument("nonfinite exchange");
    if(a.endTime<=a.startTime || a.startTime!=b.startTime || a.endTime!=b.endTime)
        throw std::invalid_argument("mismatched exchange windows");
    return {a.meanPressure-b.meanPressure,a.outwardVolume+b.outwardVolume,
            a.outwardPressureWork+b.outwardPressureWork};
}
} // namespace eon::cardio1d
