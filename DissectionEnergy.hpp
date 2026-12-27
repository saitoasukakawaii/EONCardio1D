#pragma once
#include "eoncardio1d/DissectionFriction.hpp"
#include <cstdint>
#include <iosfwd>

namespace eon::cardio1d::dissection::detail {

// Stage quadrature uses accepted start and Euler-predicted fields.
void stageEnergy(EnergyBudget&, const Segment&, std::span<const State>, const Rates&,
                 int lanes, double weight);
// Changes in state functions use only accepted endpoints.
void storageEnergy(EnergyBudget&, const Segment&, std::span<const State> before,
                   std::span<const State> after, int lanes);
void validateEnergy(const EnergyBudget&);

inline constexpr auto energyHeader =
    "step,time_s,dt_s,work_in_J,kinetic_delta_J,free_wall_delta_J,flap_delta_J,memory_delta_J,"
    "opening_delta_J,friction_loss_J,cell_hydraulic_loss_J,mixing_loss_J,branch_loss_J,"
    "node_hydraulic_loss_J,opening_quadrature_J,remainder_J";
void writeEnergy(std::ostream&, std::uint64_t step, double time, double dt, const EnergyBudget&);

} // namespace eon::cardio1d::dissection::detail
