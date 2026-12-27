#pragma once
// Two-lumen finite volumes. All dimensional inputs use SI units.
// Component 0 is the true lumen, component 1 is the false lumen.
#include <array>
#include <cstddef>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace YAML { class Node; }
struct TimeInfo;

namespace eon::cardio1d::dissection {
using Pair = std::array<double, 2>;
using Matrix = std::array<Pair, 2>;

enum class Wall { squareRoot, linear };

struct Material {
    Pair a0;             // free-wall reference areas (m^2)
    Pair beta;           // pressure scale (Pa)
    Pair reference;      // external + diastolic pressure (Pa)
    double compliance;   // septal compliance (m^2/Pa), 0 for a locked flap
    Wall wall = Wall::squareRoot;
};

struct State {
    Pair a, q;           // actual lumen areas, discharges
};

struct Trace {
    Pair p, q;
};

struct Response {
    Pair p, freeArea;
    double shift;        // area gained by true lumen from the flap (m^2)
    Matrix stiffness;    // dp_i/dA_j at fixed material
};

double septalCompliance(Pair a0, Pair beta, Pair kappa);
State state(const Material&, Trace);
Response response(const Material&, Pair area);
Pair momentumFlux(const Material&, Trace, double rho);
double speedBound(const Material&, Trace, double rho);

// Smooth-field form of the same momentum equations, useful for tangents
// and pointwise verification. Spatial derivatives refer to physical x.
struct MaterialGradient {
    Pair a0{}, beta{}, reference{};
    double compliance = 0.;
};
struct MomentumSplit {
    Matrix fluxArea{}, crossArea{}; // dF_Q/dA and nonconservative coefficient
    Pair fluxFlow{};                // diagonal dF_Q/dQ
    Pair fluxMaterial{};            // explicit dF_Q/dx at fixed (A,Q)
    Pair source{};                  // geometry only, crossArea multiplies A_x
};
MomentumSplit linearize(const Material&, State, double rho, const MaterialGradient& = {});

// Along the same pressure/material path used in the finite volume update:
//   integral A_i/rho dp_i = conservative_i - geometry_i + nonconservative_i.
// balanced stores the cancellation-free value of conservative - geometry.
// dynamicArea excludes static changes of material in the dissipative flux.
struct PressurePath {
    Pair conservative{}, geometry{}, balanced{}, nonconservative{}, dynamicArea{};
    Pair force() const;
};
PressurePath pressurePath(const Material&, Pair pLeft, const Material&, Pair pRight, double rho);

// Each list contains *all* M+1 faces in the same axial orientation.
// There is only one copy of the coordinates in the numerical model.
class Grid {
public:
    Grid(std::vector<double> trueFaces, std::span<const double> falseFaces);
    std::size_t size() const { return x_.size() - 1; }
    double face(std::size_t j) const { return x_.at(j); }
    double dx(std::size_t j) const { return face(j+1) - face(j); }
    double center(std::size_t j) const { return face(j) + .5 * dx(j); }
private:
    std::vector<double> x_;
};

// Passive opening root, shared by distributed tears and nodal connections.
double tearFlow(double deltaP, double resistance, double quadratic);
struct Tear {
    std::string id;
    std::size_t cell;
    double resistance;           // Pa s/m^3
    double quadratic = 0;        // Pa s^2/m^6
    double flow(double deltaP) const;    // positive true -> false
};

enum class Kind { flow, pressure, resistance };
struct Boundary {
    Kind kind = Kind::flow;      // a wall is zero flow
    double value = 0;            // +x flow, static pressure or downstream pressure
    double resistance = 0;       // p = value + R q_out
};
struct Ends {
    std::array<Boundary, 2> left{}, right{};
};
// Signed axial dQ/dp restricted to the two characteristics entering a
// segment. Each row depends on both pressures at the same end.
Matrix incomingAdmittance(const Material&, Trace interior, double rho, bool left);
Trace boundaryTrace(const Material&, Trace interior, double rho,
                    const std::array<Boundary, 2>&, bool left);

struct Segment {
    Grid grid;
    std::vector<Material> material;
    double rho;
    Pair drag;                   // positive 2*pi*(gamma+2)*mu/rho, m^2/s
    std::vector<Tear> tears{};
    bool periodic = false;
    bool secondOrder = true;
    // Optional per-cell values replace the scalar coefficient in that lane.
    std::array<std::vector<double>,2> cellDrag{};
    bool totalHead = false;      // reconstruct Q and total head including local steady drag
    bool energyAudit = false;    // optional mechanical work and storage diagnostic
    double dragAt(std::size_t j, int i) const {
        return cellDrag[i].empty() ? drag[i] : cellDrag[i][j];
    }
};

// Joules over one accepted step. WK3 capacitors and all prescribed
// terminal devices are outside the control volume. A positive remainder
// is a net mechanical loss left unexplained by the modeled dissipation.
struct EnergyBudget {
    double work{}; // positive into the network
    double kinetic{}, freeWall{}, flap{}, memory{}, opening{}; // signed changes
    double friction{}, cellHydraulic{}, mixing{}, branch{}, nodeHydraulic{}; // losses
    double openingQuadrature{}; // endpoint vs midpoint work at inertial openings
    double storageChange() const { return kinetic+freeWall+flap+memory+opening; }
    double losses() const { return friction+cellHydraulic+mixing+branch+nodeHydraulic; }
    double remainder() const { return work-storageChange()-losses()-openingQuadrature; }
};

struct Rates {
    std::vector<State> rhs;
    Pair inlet{}, outlet{};      // both positive in the +x direction
    std::vector<double> transfer;
    double stepLimit;           // multiply by CFL <= 0.5
    double boundaryPower{};     // W, isolated segment when energyAudit is on
};
struct Step {
    double dt = 0;
    Pair inletVolume{}, outletVolume{};
    std::vector<double> transferVolume;
    std::vector<Pair> directionalVolume; // nonnegative forward and reverse volumes
    std::optional<EnergyBudget> energy{};
};

Rates evaluate(const Segment&, std::span<const State>, const Ends&);
// Boundary states supplied by an already solved multi-vessel junction.
// They enter the FV flux and CFL directly, without a second boundary solve.
Rates evaluateTraces(const Segment&, std::span<const State>, Trace left, Trace right);
// Both stages use both lumens. Rejected trials never change the caller's state.
// The end data at t+dt are sampled again when the step has to be shortened.
class ZielkeFriction;
using BoundarySampler = std::function<Ends(double)>;
Step advance(const Segment&, std::vector<State>&, double t, double cap, double cfl,
             const BoundarySampler& sampler = {}, ZielkeFriction* friction = nullptr);
Pair volume(const Grid&, std::span<const State>);
int run(const YAML::Node&, const TimeInfo&);
} // namespace eon::cardio1d::dissection
