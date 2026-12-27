#pragma once
#include "Dissection.hpp"
#include "WomersleyMomentum.hpp"
#include <memory>

namespace eon::cardio1d::dissection {

// Local laminar shear with velocity memory (Zielke, 1968). The hyperbolic
// law still uses unit momentum correction. The wall update, including the
// steady Poiseuille part, replaces all constant drag on this segment.
class ZielkeFriction {
public:
    // Optional section spectra in cell-major order, one per active lane.
    // Trial copies share the immutable spectra but own their own histories.
    ZielkeFriction(const Segment&, std::span<const State>, double mu, int lanes=2,
                   std::span<const womersley::WallSpectrum> spectra={});
    double stepLimit(const Segment&, std::span<const State>, int lanes=2) const;
    // Apply the integrated shear impulse to the friction-free end state.
    // 'next' is separate storage for this attempt. Both predictor and
    // corrector must use the same accepted history as their starting point.
    void apply(const Segment&, std::span<const State> old, std::span<State> trial, double dt,
               ZielkeFriction& next) const;
    double wallShear(std::size_t cell, int lane, const State&) const; // signed Pa
    double steadyDrag(std::size_t cell, int lane) const; // m^2/s, for equilibrium extrapolation
    // Exact memory storage and dissipation for the accepted velocity ramp.
    void addEnergy(EnergyBudget&, const Segment&, std::span<const State> old,
                   std::span<const State> trial, double dt, const ZielkeFriction& next) const;
private:
    const womersley::WallSpectrum& wall(std::size_t index) const {
        return spectra_ ? (*spectra_)[index] : womersley::circularWall;
    }
    std::shared_ptr<const std::vector<womersley::WallSpectrum>> spectra_;
    int lanes_;
    double mu_, rho_;
    std::vector<womersley::History> history_;
};
} // namespace eon::cardio1d::dissection
