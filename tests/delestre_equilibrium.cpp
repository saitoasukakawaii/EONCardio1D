#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
// Delestre et al. (2016), doi:10.3934/nhm.2016.11.69, section 5.1.
constexpr int cells=50;
constexpr double length=.14, endTime=5., stiffness=4.e8, density=1060.;

double radius(double x) {
    constexpr double x1=.01, x2=.0305, x3=.0495, x4=.07;
    if (x<=x1 || x>=x4) return .004;
    if (x>=x2 && x<=x3) return .005;
    const double phase=x<x2 ? (x-x1)/(x2-x1) : (x4-x)/(x4-x3);
    return .004+.0005*(1.-std::cos(std::numbers::pi*phase));
}

YAML::Node model() {
    auto cfg=YAML::Load(R"(
blood: {mu: 0}
solver: {Ccfl: 0.5}
network:
  - label: dilation
    sn: 1
    tn: 2
    inlet: external
    outletType: external
    wellBalancedArtery: true
    reconstruction: mc
    ff1: 0
    ff3: 0
)");
    cfg["blood"]["rho"]=density;
    auto v=cfg["network"][0];
    // Match the pressure potential in Eq. (8) using beta(x) = k R0(x).
    // Zero the background wall contribution so the term k_tissue R0
    // supplies the entire stiffness, at both centers and faces.
    v["k_tissue"]=stiffness;
    for (int j=0; j<=cells; ++j) {
        const double x=length*j/cells;
        v["xLists"].push_back(x);
        v["RLists"].push_back(radius(x));
    }
    return cfg;
}
} // namespace

int main() try {
    using namespace eon::cardio1d;
    CoupledNetwork net(model());
    const auto initial=net.committedFields().at(0);
    if (initial.area.size()!=cells) throw std::runtime_error("wrong grid size");
    for (int j=0; j<cells; ++j) {
        const double r=.5*(radius(length*j/cells)+radius(length*(j+1)/cells));
        const double a0=std::numbers::pi*r*r, c0=std::sqrt(stiffness*r/(2.*density));
        if (!(std::abs(initial.area[j]/a0-1.)<1.e-13 &&
              std::abs(initial.waveSpeedMPerS[j]/c0-1.)<1.e-13))
            throw std::runtime_error("reference radius or wave speed mismatch");
    }
    const std::array rest{PortCommand{1,Control::pressure,0.},PortCommand{2,Control::pressure,0.}};
    const int count=static_cast<int>(std::ceil(endTime/(.9*net.maxDt())));
    const double dt=endTime/count, volume=net.volume();
    double maxVelocity=0., maxAreaError=0., maxVolumeError=0.;
    const auto sample=[&](const Vector& state) {
        for (int j=0; j<cells; ++j) {
            const double u=state.at(cells+j)/state.at(j);
            const double error=state[j]/initial.area[j]-1.;
            if (!std::isfinite(u) || !std::isfinite(error))
                throw std::runtime_error("nonfinite equilibrium state");
            maxVelocity=std::max(maxVelocity,std::abs(u));
            maxAreaError=std::max(maxAreaError,std::abs(error));
        }
    };
    // Exercise the independent fixed-field update as well as the native
    // FV trajectory. The optional factored HLL build omits this API.
    if (net.supportsFixedFields()) {
        const auto fixed=net.fixedFieldStep(dt,net.committedCellState(),{0.,0.},
                                            Vector(2*cells),Vector(2),1.);
        sample(fixed.state);
    }
    for (int j=0; j<count; ++j) {
        net.trialStep(dt,rest);
        net.commit();
        sample(net.committedCellState());
        maxVolumeError=std::max(maxVolumeError,std::abs(net.volume()/volume-1.));
    }
    std::cout << "steps=" << count << " max_abs_U_m_s=" << maxVelocity
              << " max_relative_area_error=" << maxAreaError
              << " max_relative_volume_error=" << maxVolumeError << '\n';
    if (!(std::abs(net.time()-endTime)<1.e-10 && maxVelocity<1.e-10 &&
          maxAreaError<1.e-12 && maxVolumeError<1.e-12))
        throw std::runtime_error("Delestre rest equilibrium lost");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
