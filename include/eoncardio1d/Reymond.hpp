#pragma once

// Reymond et al., Am J Physiol Heart Circ Physiol 297 (2009), H208–H222.
// Pressure in Pa, flow in m^3/s, lengths in m. Distensibility in Pa^-1.
// Element, Windkessel and ventricular inventories use the same BDF2 stencil.
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace YAML { class Node; }

namespace eon::cardio1d::reymond {

inline constexpr double mmHg=133.322368;
enum class Profile { parabolic, womersley };
enum class HistoryOrder { linear, quadratic };
enum class Spatial { element, nodal };
enum class Junction { pressure, totalHead };

struct Settings {
    double dt=.001, rho=1050., viscosity=.004;
    double initialPressure=100.*mmHg, initialFlow=0., venousPressure=0.;
    bool creep=true;
    Junction junction=Junction::pressure;
    HistoryOrder history=HistoryOrder::quadratic;
    Spatial spatial=Spatial::element;
    Profile shear=Profile::womersley, convection=Profile::womersley;
    bool instantaneousParabolic=false; // geometry for the quasi-steady controls only
    bool conicalFriction=false; // integrate instantaneous Poiseuille resistance on a frustum
};

// Eq. 21. Fractional modulation of D, C, Z by E/Emax. With followZ
// the distal resistance is a fixed multiple of the proximal resistance.
// All response parameters must be supplied explicitly for each such vessel.
struct Compression {
    double epsilon, alpha, beta;
    bool followZ;
};

struct Load { double Z, R, C; };
struct Vessel {
    std::string label;
    int start, end;
    double length, proximalRadius, distalRadius, distensibility, creep;
    std::size_t elements;
    double externalPressure=0.;
    std::optional<Load> load=std::nullopt;
    std::optional<Compression> compression=std::nullopt;
};

struct Heart {
    double deadVolume=15.e-6, initialVolume=190.e-6;
    double fillingPressure=14.*mmHg, fillingResistance=.003*mmHg*1.e6;
    double kappa=500., maximumElastance=2.6*mmHg*1.e6;
};

struct Station {
    std::size_t vessel;
    double distance;
};
struct Sample {
    double p, q, area, elasticArea, wallStress, momentumFlux;
};
struct Capacitor {
    std::size_t vessel;
    double pressure, storage, outflow;
};
struct Chamber {
    double volume, isovolumicPressure, ejection, filling;
};
struct Audit {
    double inletFlow=0., distalFlow=0.;
    double junction=0., mass=0., load=0., heart=0.; // max |error|, m^3/s
    double momentum=0., head=0.; // max |error|, Pa
    double inventoryRate=0., totalVolume=0., minAreaRatio=1.;
    int iterations=0;
};

// Positive q points along a vessel. Pressure (or optionally total pressure)
// is shared at nodes. Samples always report static pressure. After failure the
// previously accepted state, including all history variables, is reusable.
class Network {
    struct Impl;
    std::unique_ptr<Impl> impl_;
public:
    Network(Settings, std::vector<Vessel>, int inletNode, std::optional<Heart> = {});
    ~Network();
    Network(Network&&) noexcept;
    Network& operator=(Network&&) noexcept;
    std::span<const Station> stations() const;
    std::span<const Sample> samples() const;
    std::span<const Capacitor> capacitors() const;
    std::optional<Chamber> chamber() const;
    std::size_t nodeCount() const;
    Audit advanceInflow(double flow);
    Audit advanceHeart(double isovolumicElastance);
};

int run(const YAML::Node&);

} // namespace eon::cardio1d::reymond
