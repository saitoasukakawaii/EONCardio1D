#pragma once
// Kroon et al., Comput Math Methods Med 2012, doi:10.1155/2012/156094.
// Separate pressure/flow formulation. SI, constant zero external pressure.
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace YAML { class Node; }

namespace eon::cardio1d::kroon {

struct Parameters {
    double rho=1050., viscosity=.0045, poisson=.5, period=1.;
    double p0=13300., p1=2700., p2=4000., beta1=.4, beta2=5.;
};

struct Geometry { double area, compliance; };

// Eq. 3–5 evaluated at one material station. The velocity profile is frozen
// at the reference radius. The area primitive is anchored at A(p0) = pi*r^2.
class Section {
    double a0_, ca_, x_, delta_, mu_, p0_, p1_, p2_, beta1_, beta2_, atan0_;
public:
    Section(const Parameters&, double radius, double thickness, double young);
    Geometry evaluate(double pressure) const;
    double referenceArea() const { return a0_; }
    double boundaryFraction() const { return x_; }  // 1 - zeta
    double momentumFactor() const { return delta_; }
    double shear(double area, double q, double dpdx) const;
};

struct Load { double Z, R, C; };
struct Vessel {
    std::string label;
    int start, end;
    double length, proximalRadius, distalRadius, thickness, young;
    std::size_t elements;
    std::optional<Load> load;
};

enum class Mass { pressure, area };
enum class Momentum { lagged, implicit };
struct Settings {
    Parameters material;
    double dt=.001, initialPressure=13300., venousPressure=0.;
    Mass mass=Mass::pressure;  // Eq. 12, or a conservative nonlinear extension
    Momentum momentum=Momentum::lagged;  // implicit requires Mass::area
};

struct Station {
    std::size_t vessel;       // input index
    double distance;
};
struct Sample {
    double p, q, area;        // positive q points along the vessel
};
struct Capacitor {
    std::size_t vessel;
    double pressure;
};
struct Audit {
    // Maximum absolute residuals, flow in m^3/s, momentum in Pa.
    double junction=0., load=0., mass=0., momentum=0.;
    // BDF2 of actual volume + distal discharge - imposed flow (m^3/s).
    double inventoryRate=0., distalFlow=0.;
    double minimumAreaRatio=1.;
    int iterations=0;
};

// Nodal pressure assembly including WK3s, arbitrary junctions and loops.
// The initial two levels have uniform pressure and zero flow. A failed step
// leaves both histories, all exposed traces and capacitor pressures intact.
class Network {
    struct Impl;
    std::unique_ptr<Impl> impl_;
public:
    Network(Settings, std::vector<Vessel>, int inletNode);
    ~Network();
    Network(Network&&) noexcept;
    Network& operator=(Network&&) noexcept;
    std::span<const Station> stations() const;
    std::span<const Sample> samples() const;
    std::span<const Capacitor> capacitors() const;
    std::size_t nodeCount() const;  // excludes WK3 capacitors
    Audit advance(double newInflow);
};

int run(const YAML::Node&);

} // namespace eon::cardio1d::kroon
