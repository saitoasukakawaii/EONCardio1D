#pragma once
#include "eoncardio1d/Dissection.hpp"

// Common half-cell equilibrium reconstruction for dissected tubes and
// the ordinary arteries incident on their nodes. All heads in Pa.
namespace eon::cardio1d::dissection::detail {
struct HeadCell {
    Trace left, right;         // limited states seen by the numerical flux
    Trace steadyL, steadyR;    // equilibrium continued from this cell center
    Pair restore{};            // steady drag accounted for in the wall history update
};

std::vector<HeadCell> reconstructHead(const Segment&, std::span<const State>,
                                      std::span<const Trace> mean, int lanes, const ZielkeFriction*);
Trace steadyEnd(const Segment&, std::size_t j, const State&, Trace center, bool left, int lanes,
                const ZielkeFriction*);
// Flux and source before applying the integrated wall impulse.
Rates spatialRates(const Segment&, std::span<const State>, const Ends&,
                   const std::array<Trace,2>* solved, const ZielkeFriction*);
} // namespace eon::cardio1d::dissection::detail
