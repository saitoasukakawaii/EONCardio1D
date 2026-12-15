#include "eoncardio1d/MonolithicBE.hpp"
#include <eoncardio0d/experimental/residual_network.hpp>
#include <yaml-cpp/yaml.h>
#include <array>
#include <iomanip>
#include <iostream>
#include <string>

using namespace eon::cardio1d;
namespace zd = eon::cardio::experimental;
namespace {
constexpr double dt = 1e-4;
constexpr double residualTolerance = 1e-10;
constexpr double rootTolerance = 2e-8;
constexpr std::size_t stepsPerFixture = 3;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

enum class Topology { chain, bifurcation, trifurcation, confluence };
struct Fixture { Topology topology; const char* name; std::size_t vessels, inlets, outlets; };
constexpr std::array fixtures{
    Fixture{Topology::chain, "chain", 3, 1, 1},
    Fixture{Topology::bifurcation, "bifurcation", 3, 1, 2},
    Fixture{Topology::trifurcation, "trifurcation", 4, 1, 3},
    Fixture{Topology::confluence, "confluence", 3, 2, 1}
};
struct Choice { MonolithicPreconditioner value; const char* name; };
constexpr std::array choices{
    Choice{MonolithicPreconditioner::cellJacobi, "cellJacobi"},
    Choice{MonolithicPreconditioner::vesselTridiagonal, "vesselTridiagonal"},
    Choice{MonolithicPreconditioner::vesselSchur, "vesselSchur"},
    Choice{MonolithicPreconditioner::junctionSchur, "junctionSchur"},
    Choice{MonolithicPreconditioner::junctionSparseSchur, "junctionSparseSchur"}
};

// One cell deliberately avoids interior limiter switching surfaces. These
// short trajectories qualify junction coupling and publication, not general
// MUSCL nonlinear convergence, temporal order or physiological stability.
YAML::Node config(Topology topology) {
    auto cfg = YAML::Load("blood: {rho: 1060., mu: 0.004, sigma: 0.5}\n"
        "solver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}\nnetwork: []");
    const auto append = [&](int start, int end, bool inlet, bool outlet) {
        auto v = YAML::Load("{L: 0.04, M: 1, R0: 0.003, E: 700000., h0: 0.0003, "
            "Pd: 0., Pext: 0., Pinit: 3866.349, reconstruction: mc}");
        v["label"] = "v" + std::to_string(cfg["network"].size());
        v["sn"] = start; v["tn"] = end;
        if (inlet) v["inlet"] = "external";
        if (outlet) v["outletType"] = "external";
        cfg["network"].push_back(v);
    };
    if (topology == Topology::chain) {
        append(1, 2, true, false); append(2, 3, false, false); append(3, 4, false, true);
    } else if (topology == Topology::confluence) {
        append(1, 3, true, false); append(2, 3, true, false); append(3, 4, false, true);
    } else {
        append(1, 2, true, false);
        const int daughters = topology == Topology::bifurcation ? 2 : 3;
        for (int k = 0; k < daughters; ++k) append(2, 3 + k, false, true);
    }
    return cfg;
}

zd::ResidualNetwork model() {
    zd::ResidualNode a, b;
    a.name = "a"; b.name = "b"; a.initial_volume = 30.; b.initial_volume = 28.;
    zd::ResidualBranch r;
    r.name = "return"; r.from = "b"; r.to = "a"; r.r = 3.;
    return {{a, b}, {r}};
}

struct Summary {
    std::size_t fixtures = 0, acceptedSteps = 0, primarySolves = 0, replaySolves = 0, rejections = 0;
    std::size_t newtonIterations = 0, linearIterations = 0, endpointRows = 0;
    double residual = 0., rootGap = 0., inventoryDefectMl = 0., ledgerChangeMl = 0.;
};

double actualResidual(MonolithicBE& problem, const Vector& candidate) {
    const auto residual = problem.residual(candidate);
    const auto& scales = problem.residualScale();
    double worst = 0.;
    for (std::size_t k = 0; k < residual.size(); ++k) {
        const double scaled = std::abs(residual[k] / scales[k]);
        require(std::isfinite(scaled), "nonfinite actual scaled residual");
        worst = std::max(worst, scaled);
    }
    require(std::isfinite(worst) && worst <= residualTolerance, "actual nonlinear residual gate failed");
    return worst;
}

// Reconstruct inventory from accepted vectors and the two explicit fixture
// storage DOFs. Do not use MonolithicBE::audit() or CoupledNetwork::volume().
long double inventoryMl(const CellResidualLayout& layout, const Vector& cells,
    const Vector& zero, std::size_t va, std::size_t vb) {
    layout.validateState(cells);
    long double total = static_cast<long double>(zero.at(va)) + zero.at(vb);
    for (const auto& block : layout.blocks())
        for (std::size_t j = 0; j < block.cells; ++j)
            total += 1e6L * block.dx * cells[block.areaOffset + j];
    require(std::isfinite(total), "nonfinite independent inventory");
    return total;
}

Summary run(const Fixture& fixture, bool reverseBindings) {
    CoupledNetwork network(config(fixture.topology));
    const auto zero = model();
    const auto initial = zero.initial();
    MonolithicState accepted{initial.time_s, initial.x};
    const auto layout = network.cellResidualLayout();
    const auto n1 = layout.size();
    require(layout.blocks().size() == fixture.vessels && n1 == 2 * fixture.vessels,
        "fixture vessel/cell count");
    const auto va = zero.dof("V_a"), vb = zero.dof("V_b"), external = zero.dof("external_net_ml");
    std::vector<StoragePortBinding> bindings;
    std::size_t inlets = 0, outlets = 0;
    for (const auto& port : network.ports()) {
        const bool inlet = port.end == End::inlet;
        inlet ? ++inlets : ++outlets;
        // Swap physical reservoir placement as well as caller order below;
        // the second fixture reverses the native axial flow directions.
        bindings.push_back(storagePort(zero, port.node, (inlet != reverseBindings) ? "a" : "b"));
    }
    require(inlets == fixture.inlets && outlets == fixture.outlets, "fixture external port orientation");
    if (reverseBindings) std::reverse(bindings.begin(), bindings.end());
    const Vector cellScale(n1, 1e-5);
    Vector xScale(n1 + accepted.x.size(), 10.);
    std::fill(xScale.begin(), xScale.begin() + n1, 1e-5);
    const auto makeProblem = [&](const CoupledNetwork& n, const MonolithicState& z) {
        return std::make_unique<MonolithicBE>(n, z, dt,
            residualNetworkAdapter(zero, [](double, const Vector&) { return true; }), bindings, cellScale);
    };
    KrylovOptions options;
    options.relativeLinearTolerance = 1e-8;
    Summary summary; summary.fixtures = 1;
    for (std::size_t step = 0; step < stepsPerFixture; ++step) {
        const auto before = network.checkpointCommitted();
        const auto oldCells = network.committedCellState();
        const auto oldZero = accepted;
        const auto oldInventory = inventoryMl(layout, oldCells, oldZero.x, va, vb);
        const double target = network.time() + dt;
        const auto unchanged = [&] {
            require(network.checkpointCommitted() == before && !network.hasTrial() &&
                accepted.time == oldZero.time && accepted.x == oldZero.x, "read-only work changed accepted domains");
        };

        auto inspector = makeProblem(network, accepted);
        const auto guess = inspector->previous();
        const auto solve = [&](MonolithicBE& problem, const Choice& choice, const char* phase) {
            try { return problem.solve(guess, xScale, residualTolerance, options, choice.value); }
            catch (const std::exception& e) {
                throw std::runtime_error("step=" + std::to_string(step + 1) + " pc=" + choice.name +
                    " phase=" + phase + ": " + e.what());
            }
        };
        SparseEndpointStats stats;
        const auto frozen = inspector->freezeSparseJunctionSchur(guess, &stats);
        require(stats.rows == n1 && stats.rows > 0 && stats.localSolves == stats.rows &&
            stats.reducedEntries >= stats.rows && stats.factorEntries >= stats.rows,
            "missing nonzero internal junction factor");
        summary.endpointRows = std::max(summary.endpointRows, stats.rows);
        Vector probe(guess.size());
        for (std::size_t k = 0; k < probe.size(); ++k)
            probe[k] = (k < n1 ? 1e-7 : .1) * std::cos(.37 * k + .6);
        const auto frozenProbe = frozen(probe);
        require(frozenProbe == frozen(probe), "frozen junction inverse replay changed");
        unchanged();

        Vector reference, candidate;
        std::unique_ptr<MonolithicBE> candidateProblem;
        for (const auto& choice : choices) {
            // Each PC gets fresh owned scratch and exactly the same previous
            // accepted state, scales, guess, options and nonlinear equation.
            auto problem = makeProblem(network, accepted);
            require(problem->previous() == guess, "PC previous states differ");
            const auto result = solve(*problem, choice, "primary");
            require(result.nonlinear.iterations > 0 && result.jvpEvaluations > 0 && result.linearIterations > 0,
                "nonlinear junction fixture did not exercise Newton/GMRES");
            summary.residual = std::max(summary.residual, actualResidual(*problem, result.nonlinear.x));
            summary.newtonIterations += result.nonlinear.iterations;
            summary.linearIterations += result.linearIterations;
            ++summary.primarySolves;
            if (choice.value == MonolithicPreconditioner::cellJacobi) reference = result.nonlinear.x;
            require(reference.size() == result.nonlinear.x.size(), "missing reference root");
            for (std::size_t k = 0; k < reference.size(); ++k) {
                const double gap = std::abs(result.nonlinear.x[k] - reference[k]) / xScale[k];
                require(std::isfinite(gap) && gap <= rootTolerance, "PC changed nonlinear junction root");
                summary.rootGap = std::max(summary.rootGap, gap);
            }
            unchanged();
            if (choice.value == MonolithicPreconditioner::junctionSparseSchur) {
                candidate = result.nonlinear.x;
                candidateProblem = std::move(problem);
            }
        }
        require(bool(candidateProblem) && frozenProbe == frozen(probe), "frozen factor changed during nonlinear solves");

        // Reject independent corruption in each domain before the joint
        // publication, checking both committed domains and pending-trial state.
        for (bool corruptZero : {false, true}) {
            auto bad = candidate;
            if (corruptZero) bad[n1 + va] += .01;
            else bad[layout.blocks().front().areaOffset] *= 1.01;
            bool rejected = false;
            try { candidateProblem->accept(network, accepted, bad); }
            catch (const std::runtime_error&) { rejected = true; }
            require(rejected, "corrupted coupled candidate was accepted");
            unchanged(); ++summary.rejections;
        }

        // Restore the actual serialized checkpoint into a fresh native
        // network, then repeat the sparse Newton solve and the joint commit.
        CoupledNetwork replay(config(fixture.topology));
        replay.restoreCommitted(before);
        MonolithicState replayZero = oldZero;
        require(replay.checkpointCommitted() == before, "serialized replay checkpoint differs");
        auto replayProblem = makeProblem(replay, replayZero);
        require(replayProblem->previous() == guess, "restart changed monolithic previous state");
        const auto replayResult = solve(*replayProblem, choices.back(), "restart");
        summary.residual = std::max(summary.residual, actualResidual(*replayProblem, replayResult.nonlinear.x));
        require(replayResult.nonlinear.x == candidate, "serialized sparse nonlinear replay changed root");
        ++summary.replaySolves;
        unchanged();
        require(replay.checkpointCommitted() == before && !replay.hasTrial() &&
            replayZero.time == oldZero.time && replayZero.x == oldZero.x, "replay solve mutated accepted domains");

        const auto producerAudit = candidateProblem->audit(candidate);
        require(std::abs(producerAudit.defectMl) <= 1e-7 + 1e-10 * producerAudit.scaleMl,
            "coupled audit gate failed");
        const auto acceptedResult = candidateProblem->accept(network, accepted, candidate);
        const auto newCells = network.committedCellState();
        require(network.time() == target && accepted.time == target && !network.hasTrial() &&
            acceptedResult.startTime == oldZero.time && acceptedResult.endTime == target,
            "joint publication time or trial state");
        require(newCells == Vector(candidate.begin(), candidate.begin() + n1) &&
            accepted.x == Vector(candidate.begin() + n1, candidate.end()), "joint publication changed candidate");
        const long double change = inventoryMl(layout, newCells, accepted.x, va, vb) - oldInventory;
        const long double externalChange = static_cast<long double>(accepted.x[external]) - oldZero.x[external];
        const double defect = static_cast<double>(std::abs(change - externalChange));
        // The fixture has only internal exchange: there is no external source.
        require(std::isfinite(defect) && defect <= 1e-7, "independent accepted inventory gate failed");
        require(std::abs(externalChange) <= 1e-12L, "internal flow contaminated external-volume ledger");
        summary.inventoryDefectMl = std::max(summary.inventoryDefectMl, defect);
        summary.ledgerChangeMl = std::max(summary.ledgerChangeMl, static_cast<double>(std::abs(externalChange)));
        ++summary.acceptedSteps;
        const auto after = network.checkpointCommitted();
        const auto afterZero = accepted;
        require(after != before && frozenProbe == frozen(probe), "commit changed previously frozen inverse");

        replayProblem->accept(replay, replayZero, replayResult.nonlinear.x);
        require(replay.checkpointCommitted() == after && replayZero.time == accepted.time &&
            replayZero.x == accepted.x && !replay.hasTrial(), "serialized replay publication differs");
        bool staleRejected = false;
        try { candidateProblem->accept(network, accepted, candidate); }
        catch (const std::logic_error&) { staleRejected = true; }
        require(staleRejected && network.checkpointCommitted() == after && !network.hasTrial() &&
            accepted.time == afterZero.time && accepted.x == afterZero.x, "stale accept changed committed state");
        ++summary.rejections;
    }
    std::cout << std::setprecision(12) << "native nonlinear junction topology=" << fixture.name
        << " reverse_bindings=" << reverseBindings << " vessels=" << fixture.vessels << " cells_per_vessel=1"
        << " steps=" << summary.acceptedSteps << " primary_solves=" << summary.primarySolves
        << " replay_solves=" << summary.replaySolves << " rejections=" << summary.rejections
        << " endpoint_rows=" << summary.endpointRows << " max_scaled_residual=" << summary.residual
        << " max_scaled_root_gap=" << summary.rootGap << " max_inventory_defect_ml=" << summary.inventoryDefectMl
        << " max_external_ledger_change_ml=" << summary.ledgerChangeMl
        << " Newton_total=" << summary.newtonIterations << " GMRES_total=" << summary.linearIterations << " PASS\n";
    return summary;
}
} // namespace

int main() try {
    Summary total;
    for (const auto& fixture : fixtures) for (bool reverse : {false, true}) {
        Summary s;
        try { s = run(fixture, reverse); }
        catch (const std::exception& e) {
            throw std::runtime_error(std::string(fixture.name) + " reverse_bindings=" + std::to_string(reverse) + ": " + e.what());
        }
        total.fixtures += s.fixtures; total.acceptedSteps += s.acceptedSteps;
        total.primarySolves += s.primarySolves; total.replaySolves += s.replaySolves; total.rejections += s.rejections;
        total.newtonIterations += s.newtonIterations; total.linearIterations += s.linearIterations;
        total.residual = std::max(total.residual, s.residual); total.rootGap = std::max(total.rootGap, s.rootGap);
        total.inventoryDefectMl = std::max(total.inventoryDefectMl, s.inventoryDefectMl);
    }
    require(total.fixtures == 8 && total.acceptedSteps == 24 && total.primarySolves == 120 &&
        total.replaySolves == 24 && total.rejections == 72, "nonlinear junction qualification coverage");
    std::cout << std::setprecision(12) << "native nonlinear junction fixtures=" << total.fixtures
        << " accepted_steps=" << total.acceptedSteps << " primary_solves=" << total.primarySolves
        << " replay_solves=" << total.replaySolves << " rejections=" << total.rejections
        << " max_scaled_residual=" << total.residual << " max_scaled_root_gap=" << total.rootGap
        << " max_inventory_defect_ml=" << total.inventoryDefectMl
        << " Newton_total=" << total.newtonIterations << " GMRES_total=" << total.linearIterations << " PASS\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
