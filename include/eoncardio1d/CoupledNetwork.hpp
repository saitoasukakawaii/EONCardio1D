#pragma once
#include "Port.hpp"
#include "CuffWindow.hpp"
#include "WindowJunctionTangent.hpp"
#include "Multiport.hpp"
#include "Exchange.hpp"
#include "PressureWaveform.hpp"
#include "VenousValve.hpp"
#include "StenosisCoupling.hpp"
#include "LocalTime.hpp"
#include "TerminalLoad.hpp"
#include "NetworkResidual.hpp"
#include "PortTangent.hpp"
#include "ImplicitBlocks.hpp"
#include "VesselBlockPreconditioner.hpp"
#include "DirectionalBaseCache.hpp"
#include "PressureCouplingColumns.hpp"
#include "JunctionCorrection.hpp"
#include <memory>
#include <span>
#include <string>
#include <vector>
namespace YAML { class Node; }

namespace eon::cardio1d {
struct PortInfo { std::size_t node; std::string vessel; End end; };
struct PortResult {
    std::size_t node; PortSample fluxState; // last substep face state
    double outwardVolume=0, meanPressure=0, outwardPressureWork=0;
    double outwardMoment=0; // sum s_mid * substep outward volume
};
struct ValveResult {
    std::size_t node;
    ValveSample last;
    double forwardVolume=0, dissipatedHeadWork=0, openDuration=0;
};
// Signed axial transfer and separated inertial/resistive work over a window.
struct StenosisResult {
    std::size_t node=0;
    StenosisSample last{};
    double signedVolume=0, dissipatedWork=0, storageChange=0, backwardEulerDefect=0;
    double headWork=0;
};
struct StepResult {
    double startTime, endTime, volumeBefore, volumeAfter;
    double outwardVolume, volumeResidual; // V_after - V_before + outwardVolume
    std::vector<PortResult> ports;
    std::size_t substeps=0;
    std::vector<ValveResult> valves; // stateless internal check valves
    std::vector<StenosisResult> stenoses; // opt-in stateful arterial junctions
    jrs::Diagnostics junctions{};
    double cuffPressureMmHg=0, cuffDisplacementMl=0; // trial endpoint
    CuffWindow cuffWindow{}; // optional, trial-local
    // Opt-in candidate-only pressure tangent. Empty on unsupported or nonsmooth branches.
    // Port Jacobian rows are outward volumes. State matrices are [pressure column][flattened cell].
    // Offsets (including terminal sentinel) follow committedFields vessel order.
    std::vector<std::size_t> sensitivityCellOffsets,sensitivityPreviousAreaOffsets;
    std::vector<std::string> sensitivityVessels;
    Matrix outwardVolumeJacobian, areaSensitivity, flowSensitivity, previousAreaSensitivity;
    Matrix outwardWorkJacobian;
    // Local last-substep implicit junction receipts only; not the macro-window network Jacobian.
    std::vector<JunctionTangent> lastJunctionTangents;
    bool lastJunctionTangentsComplete=false;
    PortWindowExchange exchange(std::size_t k) const {
        const auto& p=ports.at(k);
        return {startTime,endTime,p.outwardVolume,p.meanPressure,p.outwardPressureWork};
    }
};

// Instantaneous spatial RHS, with algebraic junctions already eliminated.
// Port samples use the same outward convention and order as ports().
struct CellSpatialRhs {
    std::vector<double> rhs; // dA/dt, dQ/dt in CellResidualLayout order
    std::vector<PortSample> ports;
    SpatialMassBalance mass;
};
// Instantaneous elastic end states. Both flows follow the vessel axis
// from sn to tn, including at internal junctions.
struct VesselEndState {
    double area, axialFlow, staticPressurePa;
};
struct VesselEnds {
    std::string label;
    VesselEndState inlet, outlet;
};
// Command directions are aligned with the caller's command array, not ports().
struct CellPortCommandDirection { double dValue=0.,dImpedance=0.; };
struct CellSpatialDirection {
    CellSpatialRhs primal;
    std::vector<double> rhsDirection;
    std::vector<PortDirection> ports; // ordered as ports()
    SpatialMassBalance massDirection;
    bool smooth=true; // all reconstruction and wave selectors smooth
    bool krylovLinear=true; // permits fixed MC and HLL selections
};
struct VesselCfl { std::string label; std::size_t cells; double limit; };
struct LocalLoadResult {
    Outlet final;
    double distalVolume=0, storageChange=0, maxPressureResidual=0;
};
struct LocalStepResult {
    StepResult step;
    std::vector<std::size_t> vesselUpdates;
    std::size_t cellUpdates=0, synchronousCellUpdates=0;
    double maxLocalVolumeResidual=0;
    std::vector<LocalLoadResult> loads; // ordered by outlet, populated only for loaded LTS
    // Internal stateless node evaluations and exact-key reuses; all are audited.
    std::size_t junctionSolves=0, junctionReuses=0;
};
struct VesselSnapshot {
    std::string label;
    Vector area, flow, previousArea;
    // Physical cell centers and native static wall-law pressure (SI).
    // staticPressurePa is empty for viscoelastic vessels: this diagnostic
    // never presents an elastic-only value as their total wall pressure.
    Vector positionM, staticPressurePa;
    // Local elastic wave speed at the same cell centers, in m/s. As for
    // staticPressurePa, leave this empty for a history-dependent wall.
    Vector waveSpeedMPerS;
    // Only for history-dependent walls. Includes the viscous term from
    // the last actual substep, with zero rate at the initial condition.
    Vector viscoelasticPressurePa;
};
// Fixed-step arbitrary-field map with its directional derivative.
// State layout [all vessel cell areas, all axial flows] in native vessel order;
// outward integrated volumes in native port order.
struct FixedFieldStep {
    Vector state, outwardVolume, stateDirection, outwardVolumeDirection;
};

// A single transactional 1D network, with all terminal nodes marked external.
// One command per port per step, in SI units. No implicit 0D coupling iteration
// is performed here: a caller may repeat trialStep and only commit on convergence.
class CellResidualEvaluator;
class CoupledNetwork {
public:
    explicit CoupledNetwork(const YAML::Node& config);
    ~CoupledNetwork();
    CoupledNetwork(const CoupledNetwork&) = delete;
    CoupledNetwork& operator=(const CoupledNetwork&) = delete;
    const std::vector<PortInfo>& ports() const noexcept;
    double time() const noexcept;     // committed time
    double volume() const noexcept;   // committed blood volume, m^3
    double maxDt() const noexcept;    // committed state CFL limit, including Ccfl
    bool hasTrial() const noexcept;
    // Deep, independently owned copy; rejects any pending trial.
    std::unique_ptr<CoupledNetwork> cloneCommitted() const;
    // Versioned, exact-configuration restart. Restore is atomic on failure.
    std::string checkpointCommitted() const;
    void restoreCommitted(const std::string& payload);
    // Copies physical cell fields and viscoelastic history; never exposes a trial.
    std::vector<VesselSnapshot> committedFields() const;
    // Explicit copy of the pending trial endpoint. Never publishes state;
    // committedFields() still rejects pending trials.
    std::vector<VesselSnapshot> trialFields() const;
    // MONO-01: reference semi-discrete operator on arbitrary admissible
    // elastic cell states, no time advance and no accepted-state mutation.
    // Stateful nodes, viscoelasticity and valves are not supported here.
    CellResidualLayout cellResidualLayout() const;
    std::vector<double> committedCellState() const;
    bool supportsCellResidual() const;
    CellSpatialRhs evaluateCellRhs(std::span<const double> state,
                                  std::span<const PortCommand> commands) const;
    // Construct once from an accepted, supported elastic configuration.
    // The evaluator owns its scratch network and may outlive this instance.
    std::unique_ptr<CellResidualEvaluator> makeCellResidualEvaluator() const;
    // Local CFL diagnostics at committed state only.
    std::vector<VesselCfl> committedCfl() const;
    // Experimental dyadic LTS: frozen local Hancock predictors,
    // shared microtick node solves, separately integrated A/Q boundary fluxes.
    // Elastic vessels with stateless internal check valves and held external
    // conditions. No higher order or stability claim beyond the tested regime.
    // Entire window rolls back. Viscoelastic and stenosis local stepping remain unsupported.
    bool supportsLocalTime() const;
    // Sample an affine external pressure at each shared microtick midpoint.
    // Local Hancock predictors remain frozen; not a second-order LTS claim.
    LocalStepResult trialLocalPressureWaveform(double dt,const PressureWaveform& pressure,
                                               double fraction=.5,std::size_t maxTicks=1024);
    LocalStepResult trialLocalWindow(double dt,std::span<const PortCommand> commands,
                                     double fraction=.5,std::size_t maxTicks=1024);
    // One prescribed inward flow, ordered R/RCR loads at all outlets.
    // Input loads are immutable. Evolve copies at every shared microtick;
    // caller must publish final loads together with the accepted network.
    LocalStepResult trialLocalLoadedWindow(double dt,double input,std::span<const Outlet> loads,
                                           double fraction=.5,std::size_t maxTicks=1024);
    // Experimental BE preparation of an independently converged candidate.
    // No mutation on rejection; normal commitPrepared()/rollback() contract.
    StepResult prepareCellBackwardEuler(double dt,std::span<const double> candidate,
        std::span<const PortCommand> commands,std::span<const double> residualScale,
        double tolerance=1e-10);
    // Fixed-grid map with native junctions. State and direction both use
    // [all areas, all flows]. For a multi-vessel committedCellState() call
    // cellResidualLayout().toFixedFields() before this map, and the inverse
    // fromFixedFields() before using the result in cell residuals.
    bool supportsFixedFields() const noexcept;
    FixedFieldStep fixedFieldStep(double dt,const Vector& previous,const Vector& pressure,
        const Vector& previousDirection,const Vector& pressureDirection,double cflFraction) const;
    // Verify the supplied globally solved end state against an independent
    // native explicit step and commit those supplied fields (not its computed fields).
    StepResult acceptFixedFieldStep(double dt,const Vector& state,const Vector& pressure,double cflFraction);
    StepResult trialStep(double dt, std::span<const PortCommand> commands);
    // Piecewise constant commands over an entire macro-step, with CFL subcycling.
    StepResult trialWindow(double dt, std::span<const PortCommand> commands,
                           double cflFraction=0.8, std::size_t maxSubsteps=10000);
    // Shared fixed substep grid; pressure is evaluated at each midpoint.
    // Reject the entire trial if any substep violates the local CFL bound.
    StepResult trialPressureWaveform(double dt,const PressureWaveform& pressure,
                                     std::size_t substeps,double cflFraction=0.8);
    StepResult trialWindowLinearized(double dt, std::span<const PortCommand> commands,
                           double cflFraction=0.8, std::size_t maxSubsteps=10000);
    // Same midpoint subwindow schedule as the coupling adapter (.9*cfl).
    // startPressure is in native port order; endpoint commands may be unordered.
    StepResult trialRampLinearized(double dt, std::span<const PortCommand> endpoint,
                           const Vector& startPressure,double cflFraction=0.8,
                           std::size_t maxSubsteps=10000);
    // Full-window mean static pressure derivatives w.r.t. outward flow.
    // All ports must be flow-controlled. Leaves no pending trial.
    Matrix flowResponse(double dt, const Vector& flows, const Vector& scales,
                        double cflFraction=0.8);
    void rollback() noexcept;
    void commit();
    // Internal two-phase commit contract: call only after hasTrial() is true.
    void commitPrepared() noexcept;
private:
    friend class CellResidualEvaluator;
    std::vector<VesselSnapshot> sampleFields() const;
    StepResult trialImpl(double dt, std::span<const PortCommand> commands,
                         bool subcycle, double cflFraction, std::size_t maxSubsteps, bool linearize=false,
                         const Vector* startPressure=nullptr,bool recordJunctions=false,
                         const PressureWaveform* waveform=nullptr);
    LocalStepResult trialLocalImpl(double dt,std::span<const PortCommand> commands,
                                  double fraction,std::size_t maxTicks,std::span<const Outlet> loads,
                                  const PressureWaveform* waveform=nullptr);
    struct Impl;
    std::unique_ptr<Impl> impl;
};
// Reusable reference spatial evaluator. Each call supplies the complete
// candidate and all port commands. No accepted state is ever advanced.
// One context per concurrent caller; this mutable workspace is not reentrant.
class CellResidualEvaluator {
public:
    ~CellResidualEvaluator();
    CellResidualEvaluator(const CellResidualEvaluator&)=delete;
    CellResidualEvaluator& operator=(const CellResidualEvaluator&)=delete;
    const CellResidualLayout& layout() const noexcept;
    const std::vector<PortInfo>& ports() const noexcept;
    CellSpatialRhs evaluate(std::span<const double> state,
                            std::span<const PortCommand> commands);
    // Resolve both ends of every vessel from the supplied instantaneous
    // state and commands, in layout order. No time predictor or advance.
    // For RCR give the current Pc and Rp, without averaging a future step.
    std::vector<VesselEnds> sampleVesselEnds(std::span<const double> state,
                                            std::span<const PortCommand> commands);
    // With selectNewtonMC freeze zero differences and exact active ties
    // for both MC and characteristic_csl at a fixed Newton base.
    // Analytic active-branch spatial direction; same immutable geometry.
    // Throws on discontinuous branches or inconsistent native primal states.
    CellSpatialDirection evaluateDirection(std::span<const double> state,
        std::span<const PortCommand> commands,std::span<const double> direction,
        std::span<const CellPortCommandDirection> commandDirections,bool selectNewtonMC=false);
    // Exact-key cache is scoped to this nonreentrant evaluator.
    DirectionalBaseStats directionalBaseStats() const noexcept;
    // Local pressure-controlled port columns in ports() order, using the
    // same zero-predictor native base. Does not assemble a full network JVP.
    std::vector<PressurePortLinearization> pressurePortColumns(std::span<const double> state,
        std::span<const PortCommand> commands);
    // Off-vessel entries of the fixed-step BE cell Jacobian at stateless
    // internal nodes. Diagonal vessel blocks remain the frozen approximation.
    // Uses only local endpoint derivatives, no full-network JVP basis sweep.
    std::vector<SchurEntry> junctionCrossEntries(std::span<const double> state,
        std::span<const PortCommand> commands,double dt);
    CellBlockJacobi cellBlockJacobi(std::span<const double> state,double dt) const;
    VesselBlockTridiagonal vesselBlockTridiagonal(std::span<const double> state,double dt) const;
    // Strong output guarantee: output is unchanged on any failure.
    // Swapping completed buffers permits reuse with a persistent output.
    void evaluateInto(std::span<const double> state,
                      std::span<const PortCommand> commands,
                      CellSpatialRhs& output);
private:
    friend class CoupledNetwork;
    explicit CellResidualEvaluator(const CoupledNetwork& accepted);
    const CellSpatialRhs& prepareDirectionalBase(std::span<const double> state,
        std::span<const PortCommand> commands);
    struct Impl;
    std::unique_ptr<Impl> impl;
};
} // namespace eon::cardio1d
