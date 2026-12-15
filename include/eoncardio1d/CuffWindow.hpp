#pragma once
#include "JunctionDiagnostics.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace eon::cardio1d {

// A window belongs to a single trial or native output interval. Neither the
// Riemann solver nor the cuff retains monitoring state across trial rollbacks.
struct CuffWindow {
    struct Node {
        std::size_t id=0, degree=0;
        jrs::Diagnostics stats{};
        double lastMidpoint=0., lastHeadPa=0.;
        // Largest outgoing compressive pressure jump on a single ray.
        // Vessel IDs are one-based network positions. Zero means no peak.
        std::size_t peakVessel=0;
        bool peakAtStart=false;
        double peakPa=0., peakTime=0., peakSpeed=0.;
    };
    struct Segment {
        std::size_t vessel=0, cell=0;
        double area=0., ratio=0., ptmMmHg=0., flow=0.;
        double compressedSeconds=0., peakRadialVelocity=0., peakTime=0.;
        void sample(double end,double dt,double a,double a0,double ptm,double q) {
            // Integrate time below A0 with a linear area interpolant.
            if (area<a0 && a<a0) compressedSeconds+=dt;
            else if ((area<a0)!=(a<a0))
                compressedSeconds+=dt*(a0-std::min(area,a))/std::abs(a-area);
            const double speed=(a-area)/(std::sqrt(std::numbers::pi)*
                (std::sqrt(a)+std::sqrt(area))*dt);
            if (std::abs(speed)>std::abs(peakRadialVelocity)) {
                peakRadialVelocity=speed;
                peakTime=end-.5*dt;
            }
            area=a; ratio=a/a0; ptmMmHg=ptm; flow=q;
        }
    };
    std::vector<Node> nodes;
    std::vector<Segment> segments;
};
} // namespace eon::cardio1d
