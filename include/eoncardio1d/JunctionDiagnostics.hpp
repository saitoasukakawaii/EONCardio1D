#pragma once
#include <cstddef>
namespace eon::cardio1d::jrs {
struct Diagnostics {
    std::size_t solves=0, shocks=0, fans=0, sonic=0, incident=0, supercritical=0;
    std::size_t twoIncoming=0, twoOutgoing=0; // both characteristics, initial state
    double constraintWork=0.; // signed pressure work at sonic or fixed inflow faces
    double maxIndex=0., maxImbalance=0., dissipatedWork=0.;
};

}
