#pragma once
#include "Dissection.hpp"
#include <filesystem>
#include <memory>
#include <optional>

namespace eon::cardio1d::dissection {

// At a junction, +w points FROM the node into the incident vessel. All
// public Trace::q and prescribed flow values retain the vessel's +x sign.
struct Connection {
    int node = 0;
    std::optional<Boundary> terminal;  // only isolated ends with no nodal condition
    double resistance = 0.;           // Pa s/m^3, internal end loss
    double loss = 0.;                 // dimensionless, reference is interior area
};

struct Face {
    bool paired = true;
    bool left = true;                 // start (sn) or end (tn)
    Material material{};
    Trace interior{};
    std::array<Connection,2> ports{};
    int size() const { return paired ? 2 : 1; }
    double sign() const { return left ? 1. : -1.; }
    // For an ordinary artery only lane zero is present.
};

// A zero-volume opening at a shared section. Its driving
// pressure is the difference of the two nodal total pressures.
struct NodeTear {
    std::string id;
    int trueNode, falseNode;
    double resistance, quadratic=0.;
    double inertance=0.;              // Pa s^2/m^3. Zero gives an algebraic opening.
    double loss(double q) const;      // signed resistive pressure drop (Pa)
};
// External supply at a junction. Positive flow enters the node, independent
// of vessel orientation. Pressure and resistance act on TOTAL nodal head H:
// H + R * injection = value. A port terminal instead uses static pressure.
struct NodeBoundary {
    int node;
    Boundary data;
};
struct NodeTransfer {
    double deltaHead, flow;           // Pa, m^3/s (positive TL -> FL)
};
// In the presence of inertance, supply one entry per tear in nodeTears
// order. A zero duration holds the accepted discharges, ignoring old heads.
// A positive duration uses the start-of-step flows AND head differences.
struct OpeningStep {
    std::span<const NodeTransfer> initial{};
    double dt=0.;
};
struct NodeCheck {
    int node;
    std::size_t degree;               // number of vessel ends, excluding openings
    double head;                      // common total pressure in Pa
    double imbalance;                 // sum w + transfer - injection (m^3/s)
    double headError;                 // maximum absolute residual (Pa)
    double power;                     // sum w*(p+rho*u*u/2) (W)
    double dissipation;               // sum w*(R*w+k*w*abs(w)) (W)
    double transfer=0.;               // net discharge from node into openings
    double injection=0.;              // net supply from external node boundary
};
struct JunctionSolution {
    std::vector<Trace> traces;          // same order as incident faces
    std::vector<NodeCheck> internal;    // one check per hydraulic node
    int iterations = 0;
    std::vector<NodeTransfer> openings; // same order as the supplied nodal tears
};

// Finite-amplitude characteristic compatibility on a straight pressure path.
// For a coupled pair both pressure increments affect BOTH flows. The scalar
// and locked-membrane limits use exact subcritical Riemann invariants.
Trace characteristic(const Face&, Pair pressure, double rho);
JunctionSolution solveJunctions(std::span<const Face>, double rho, std::span<const NodeTear> = {},
                                std::span<const NodeBoundary> = {}, OpeningStep = {});

struct NetworkSample {
    std::string label, partner;
    std::size_t cell;
    double x, area, flow, pressure, flapArea;
    std::optional<double> wallShear; // signed Pa, present for Zielke wall friction
};
struct NetworkStep {
    double dt{}, externalVolume{}, volumeDefect{};
    double maxImbalance{}, maxHeadError{}, maxPowerError{};
    std::optional<EnergyBudget> energy{};
};
enum class Lumen { artery, trueLumen, falseLumen };
struct BranchSample {
    std::string label, partner;
    Lumen lumen;
    int node;
    bool left;
    std::size_t face;                  // face in the original unsplit vessel
    double x, area, flow, pressure, headLoss;
    double fromNode() const { return left ? flow : -flow; }
};
struct JunctionSnapshot {
    double time;
    std::vector<BranchSample> ports;
    std::vector<NodeCheck> internal;
    std::vector<NodeTransfer> openings; // in nodeTears order
};

// Accepted state includes cells, wall histories, RCR pressures and inertial opening flows.
// The network owns the common clock and rejects or commits all trial states together.
class Network {
public:
    explicit Network(const YAML::Node&, const std::filesystem::path& inputDirectory = ".");
    ~Network();
    Network(Network&&) noexcept;
    Network& operator=(Network&&) noexcept;
    Network(const Network&) = delete;
    Network& operator=(const Network&) = delete;
    double time() const;
    double bloodVolume() const;        // vessel lumens only
    std::vector<NetworkSample> samples() const;
    JunctionSnapshot junctions() const; // fresh traces at the accepted state, no time advance
    NetworkStep advance(double maxDt); // clips to CFL, wave knots and cycle boundaries
    void run(const std::filesystem::path& output);
private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};
} // namespace eon::cardio1d::dissection
