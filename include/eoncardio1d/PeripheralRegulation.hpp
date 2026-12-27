#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d::regulation {

// All rates in physical seconds. The slow state can evolve every beat while
// the expensive hydraulic load sees one fixed radius for several beats.
struct Parameters {
    bool enabled = false;
    double tau = 300.;               // s, independent of the Windkessel RC time
    std::uint32_t updateCycles = 0;  // 0 = automatically resolve tau with ~10 updates
    double gain = .2;
    double referenceFlow = 0.;      // m^3/s, 0 = use DC or learn from first flowing beat
    bool pulsatility = true;
    double radiusTolerance = 1.e-6;  // absolute in units of the reference radius

    std::uint32_t interval(double period) const {
        if (!std::isfinite(period) || period <= 0. || !std::isfinite(tau) || tau <= 0. ||
            !std::isfinite(gain) || gain < 0. || gain > .5 ||
            !std::isfinite(referenceFlow) || referenceFlow < 0. ||
            !std::isfinite(radiusTolerance) || radiusTolerance < 0. || radiusTolerance >= 1.)
            throw std::invalid_argument("invalid regulation Period, tau, gain, referenceFlow or radiusTolerance");
        if (updateCycles) return updateCycles;
        const double beats = tau / period / 10.;
        if (beats > std::numeric_limits<std::uint32_t>::max())
            throw std::invalid_argument("regulation interval too long, set updateCycles");
        // Avoid rounding an exact integer down for decimal inputs like T=0.8.
        return static_cast<std::uint32_t>(std::max(1., std::floor(beats +
            8. * std::numeric_limits<double>::epsilon() * beats)));
    }
};

struct Beat {
    std::uint64_t cycle = 0, updates = 0;
    double meanAbsFlow = 0., rpsi = 0., shearRatio = 1., target = 1.;
    double radius = 1., applied = 1.;
    bool updated = false;

    // Poiseuille resistance, at fixed length, relative to the original load.
    double resistanceRatio() const {
        const double area = applied * applied;
        return 1. / (area * area);
    }
};

class Controller {
    Parameters p;
    double period_, relaxation;
    std::uint32_t interval_;
    Beat beat_;
    double volume = 0., pressureIntegral = 0., maxSlope = 0.;
    double previousPressure = 0., previousTime = 0.;
    bool havePressure = false;

    void collect(double start, double end, double flow, double pressure) {
        if (end <= start) return;
        const double dt = end - start;
        volume += dt * std::abs(flow);
        pressureIntegral += dt * pressure;
        // Do not count a pressure jump from switching impedance as pulsatility.
        const double time = start + .5 * dt;
        if (havePressure && time > previousTime)
            maxSlope = std::max(maxSlope, (pressure - previousPressure) / (time - previousTime));
        previousTime = time;
        previousPressure = pressure;
        havePressure = true;
    }
    void finishBeat() {
        auto& b = beat_;
        ++b.cycle;
        b.meanAbsFlow = volume / period_;
        b.rpsi = pressureIntegral > 0. ? maxSlope / (pressureIntegral / period_) : 0.;
        if (!std::isfinite(b.meanAbsFlow) || !std::isfinite(b.rpsi) || !std::isfinite(pressureIntegral))
            throw std::runtime_error("nonfinite regulation beat");
        volume = pressureIntegral = maxSlope = 0.;
        havePressure = false;
        // With no specified operating point, a resting bed stays at its
        // reference radius until a full beat with measurable flow is available.
        if (p.referenceFlow == 0. && b.meanAbsFlow > 1.e-18) p.referenceFlow = b.meanAbsFlow;
        b.updated = false;
        if (p.referenceFlow == 0.) return;
        b.shearRatio = (b.meanAbsFlow / p.referenceFlow) / (b.applied * b.applied * b.applied);
        // Reduced shear/NO response. Wang et al. (2017), eqs. 8 and 18:
        // retain the shear scaling and pulsatility factor of the sustained
        // path, normalised to steady perfusion. No absolute NO prediction.
        auto zN = [](double slope) { return .102 / (1. + 237. * std::exp(-1.179 * slope)); };
        const double stimulus = b.shearRatio * (p.pulsatility ? (1. + zN(b.rpsi)) / (1. + zN(0.)) : 1.);
        if (!std::isfinite(stimulus)) throw std::runtime_error("invalid regulation stimulus");
        b.target = 1. + p.gain * (stimulus - 1.) / (stimulus + 1.);
        b.radius += relaxation * (b.target - b.radius);
        if (b.cycle % interval_ == 0 && std::abs(b.radius - b.applied) > p.radiusTolerance) {
            b.applied = b.radius;
            ++b.updates;
            b.updated = true;
        }
    }
public:
    Controller(Parameters parameters, double period, double dcFlow = 0.)
        : p(parameters), period_(period), relaxation(0.), interval_(p.interval(period)) {
        if (!std::isfinite(dcFlow)) throw std::invalid_argument("invalid regulation DC flow");
        if (p.referenceFlow == 0. && std::abs(dcFlow) > 1.e-18) p.referenceFlow = std::abs(dcFlow);
        relaxation = -std::expm1(-period_ / p.tau);
    }
    const Parameters& parameters() const { return p; }
    double period() const { return period_; }
    std::uint32_t interval() const { return interval_; }
    const Beat& beat() const { return beat_; }

    // One accepted FV flux held over [start,end]. Split a straddling step
    // exactly. A newly published load acts from the NEXT step onwards.
    // True indicates a completed beat, even if no refresh was due.
    bool observe(double start, double end, double flow, double pressure) {
        if (!p.enabled) return false;
        const double boundary = (beat_.cycle + 1.) * period_;
        const double eps = 16. * std::numeric_limits<double>::epsilon() * boundary;
        if (!std::isfinite(start) || !std::isfinite(end) || !(end > start) || end - start > period_ + eps ||
            !std::isfinite(flow) || !std::isfinite(pressure))
            throw std::invalid_argument("invalid regulation step, require 0 < dt <= Period and finite flux");
        if (std::abs(start - beat_.cycle * period_) <= eps) start = beat_.cycle * period_;
        if (std::abs(end - boundary) <= eps) end = boundary;
        collect(start, std::min(end, boundary), flow, pressure);
        if (end < boundary) return false;
        finishBeat();
        collect(boundary, end, flow, pressure);
        return true;
    }
};
} // namespace eon::cardio1d::regulation
