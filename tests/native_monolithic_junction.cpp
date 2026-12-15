#include "eoncardio1d/MonolithicAdaptiveBE.hpp"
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
// Compare trajectories at a common physical time on a fixed spatial grid.
void refineGrid(std::size_t cells, bool cold) {
    auto cfg = config(Topology::bifurcation);
    for (std::size_t i = 0; i < 3; ++i) {
        cfg["network"][i]["M"] = cells;
        cfg["network"][i]["Pinit"] = 3900. - 40. * i;
    }
    CoupledNetwork net(cfg);
    const auto zero = model();
    const auto initial = zero.initial();
    MonolithicState accepted{initial.time_s, initial.x};
    const auto layout = net.cellResidualLayout();
    const auto n = layout.size();

    Vector scales(n + accepted.x.size(), 10.);
    std::fill_n(scales.begin(), n, 1e-5);
    KrylovOptions options;
    options.relativeLinearTolerance = 1e-8;
    double worst = 0.;
    const auto va = zero.dof("V_a"), vb = zero.dof("V_b"), ledger = zero.dof("external_net_ml");
    const auto initialVolume = inventoryMl(layout, net.committedCellState(), accepted.x, va, vb);
    double maxDefect = 0.;
    const auto advance = [&](CoupledNetwork& network, MonolithicState& state, double h, bool firstStep) {
        MonolithicBE problem(network, state, h,
            residualNetworkAdapter(zero, [](double, const Vector&) { return true; }),
            {storagePort(zero, 1, "a"), storagePort(zero, 3, "b"), storagePort(zero, 4, "b")},
            Vector(n, 1e-5));
        const auto guess = problem.previous();
        const auto solved = problem.solve(guess, scales, residualTolerance, options,
            MonolithicPreconditioner::junctionSparseSchur);
        if (firstStep && cold) {
            // Strict JVP still reports the kink. The Newton selection is
            // fixed across directions, including non-monotone probes.
            bool guarded = false;
            try { (void)problem.jvp(guess, scales); }
            catch (const std::runtime_error& e) {
                guarded = std::string(e.what()) == "nonsmooth 1D branch is not a linear Krylov JVP";
            }
            require(guarded, "flat MC stencil unexpectedly allowed by strict JVP");
            Vector u(scales), v(scales), w(scales);
            for (std::size_t j = 0; j < scales.size(); ++j) {
                u[j] *= std::sin(.64 * j);
                v[j] *= std::cos(.45 * j);
                w[j] = u[j] - 1.7 * v[j];
            }
            const auto a = problem.newtonJvp(guess, u);
            const auto b = problem.newtonJvp(guess, v);
            const auto c = problem.newtonJvp(guess, w);
            for (std::size_t j = 0; j < scales.size(); ++j)
                require(std::abs(c[j] - (a[j] - 1.7 * b[j])) <= 1e-11 *
                    std::max({problem.residualScale()[j], std::abs(a[j]), std::abs(b[j])}),
                    "flat-stencil Newton operator is nonlinear");

            // Exact binary differences (1,3) or (3,1) exercise both
            // nonzero MC switches. Keep the area plateau and storage state.
            for (double ratio : {1., 3.}) {
                auto tied = guess;
                for (const auto& block : layout.blocks()) {
                    tied[block.flowOffset + 1] = ratio * 0x1p-27;
                    tied[block.flowOffset + 2] = 0x1p-25;
                }
                const auto ju = problem.newtonJvp(tied, u);
                const auto jv = problem.newtonJvp(tied, v);
                const auto jw = problem.newtonJvp(tied, w);
                for (std::size_t j = 0; j < scales.size(); ++j)
                    require(std::abs(jw[j] - (ju[j] - 1.7 * jv[j])) <= 1e-11 *
                        std::max({problem.residualScale()[j], std::abs(ju[j]), std::abs(jv[j])}),
                        "nonzero MC tie changed Krylov linearity");
                const auto alternate = problem.solve(tied, scales, residualTolerance, options,
                    MonolithicPreconditioner::junctionSparseSchur);
                actualResidual(problem, alternate.nonlinear.x);
                for (std::size_t j = 0; j < scales.size(); ++j)
                    require(std::abs(alternate.nonlinear.x[j] - solved.nonlinear.x[j]) <= rootTolerance * scales[j],
                        "MC tie changed cold-start root");
            }
            // Retain the previous seeded start solely as a root comparison.
            auto seeded = guess;
            for (const auto& block : layout.blocks()) for (std::size_t j = 0; j < cells; ++j) {
                const double s = double(j + 1) / cells;
                seeded[block.areaOffset + j] *= 1. + 1e-5 * s * s;
                seeded[block.flowOffset + j] = 1e-8 * (1. + s * s * s);
            }
            const auto reference = problem.solve(seeded, scales, residualTolerance, options,
                MonolithicPreconditioner::junctionSparseSchur);
            actualResidual(problem, reference.nonlinear.x);
            for (std::size_t j = 0; j < scales.size(); ++j)
                require(std::abs(reference.nonlinear.x[j] - solved.nonlinear.x[j]) <= rootTolerance * scales[j],
                    "initial guess changed cold-start root");
        }
        worst = std::max(worst, actualResidual(problem, solved.nonlinear.x));
        problem.accept(network, state, solved.nonlinear.x);
        const auto volume = inventoryMl(layout, network.committedCellState(), state.x, va, vb);
        const double defect = std::abs(volume - initialVolume);
        require(defect <= 1e-7 && std::abs(state.x[ledger] - initial.x[ledger]) <= 1e-12,
            "multicell closed inventory drift");
        maxDefect = std::max(maxDefect, defect);
    };
    if (cold) {
        // Direct startup with the unmodified committed state.
        const int steps = cells == 3 ? 16 : 8;
        for (int i = 0; i < steps; ++i) advance(net, accepted, 4e-3 / steps, i == 0);
        require(net.time() == accepted.time && std::abs(accepted.time - 4e-3) < 1e-15 &&
            !net.hasTrial(), "cold start publication");
        std::cout << std::setprecision(12) << "cold start M=" << cells << " steps=" << steps
                  << " max_scaled_residual=" << worst << " max_inventory_drift_ml=" << maxDefect << " PASS\n";
        return;
    }
    for (int i = 0; i < 4; ++i) advance(net, accepted, 1e-3, i == 0);
    Vector previous;
    double lastGap = 0.;
    for (int steps : {8, 16, 32, 64}) {
        auto branch = net.cloneCommitted();
        auto state = accepted;
        const double h = 4e-3 / steps;
        for (int i = 0; i < steps; ++i) advance(*branch, state, h, false);
        require(branch->time() == state.time && std::abs(state.time - 8e-3) < 1e-15 &&
            !branch->hasTrial(), "multicell endpoint time or publication");
        auto x = branch->committedCellState();
        x.insert(x.end(), state.x.begin(), state.x.end());
        finiteVector(x, scales.size());
        if (!previous.empty()) {
            double delta = 0.;
            for (std::size_t k = 0; k < x.size(); ++k)
                delta = std::max(delta, std::abs(x[k] - previous[k]) / scales[k]);
            require(std::isfinite(delta) && delta > 0., "invalid time refinement difference");
            std::cout << std::setprecision(12) << "multicell M=" << cells << " steps=" << steps
                      << " scaled_gap=" << delta;
            if (lastGap > 0.) {
                const double order = std::log2(lastGap / delta);
                require(order > 0., "time refinement difference did not decrease");
                if (steps == 64) require(order >= .75 && order <= 1.25, "BE finest time order");
                std::cout << " observed_order=" << order;
            }
            std::cout << '\n';
            lastGap = delta;
        }
        previous = std::move(x);
    }
    std::cout << "multicell M=" << cells << " max_scaled_residual=" << worst
              << " max_inventory_drift_ml=" << maxDefect << " PASS\n";
}

void adaptiveInterval(bool tiny) {
    auto cfg = config(Topology::bifurcation);
    for (std::size_t i = 0; i < 3; ++i) {
        cfg["network"][i]["M"] = 3;
        cfg["network"][i]["Pinit"] = 3900. - 40. * i;
    }
    CoupledNetwork net(cfg);
    auto reference = net.cloneCommitted();
    const auto zero = model();
    const auto initial = zero.initial();
    MonolithicState state{initial.time_s, initial.x}, original = state;
    const auto before = net.checkpointCommitted();
    const auto n = net.cellResidualLayout().size();
    Vector cells(n, 1e-5), scales(n + state.x.size(), 10.);
    std::fill_n(scales.begin(), n, 1e-5);
    const auto adapter = residualNetworkAdapter(zero, [](double, const Vector&) { return true; });
    const std::vector<StoragePortBinding> ports{
        storagePort(zero, 1, "a"), storagePort(zero, 3, "b"), storagePort(zero, 4, "b")};
    constexpr auto pc = MonolithicPreconditioner::junctionSparseSchur;
    KrylovOptions options;
    options.relativeLinearTolerance = 1e-8;
    MonolithicTolerances tol{scales, Vector(scales.size(), 1e-6)};
    for (auto& x : tol.absolute) x *= 1e-6;
    const Vector stops{4.1e-5, tiny ? 4.1005e-5 : 4.15e-5, 8.3e-5, 1.21e-4};
    const MonolithicStepControl bounds{tiny ? 1e-8 : 1e-6, 1e-3, 12};
    const auto layout = net.cellResidualLayout();
    const auto va = zero.dof("V_a"), vb = zero.dof("V_b"), ledger = zero.dof("external_net_ml");
    auto inventory = [&](const CoupledNetwork& network, const MonolithicState& z) {
        return inventoryMl(layout, network.committedCellState(), z.x, va, vb) - z.x[ledger];
    };
    const auto baseline = inventory(net, state);
    auto run = [&](CoupledNetwork& network, MonolithicState& z, double h, const Vector& schedule,
                   std::size_t budget, const MonolithicObserver& observer = {}) {
        return integrateAdaptiveMonolithicBE(network, z, h, schedule, budget, adapter, ports,
            cells, scales, bounds, tol, options, pc, observer);
    };
    for (const Vector& bad : {Vector{}, Vector{stops[0], stops[0]}, Vector{stops[0], 0.},
                              Vector{stops[0], std::numeric_limits<double>::infinity()}}) {
        bool invalid = false;
        try { run(net, state, 1e-3, bad, 100); }
        catch (const std::invalid_argument&) { invalid = true; }
        require(invalid && net.checkpointCommitted() == before && state.x == initial.x &&
            state.time == initial.time_s, "invalid schedule partially committed");
    }
    // A hard model error after the first stop must leave the last
    // successful joint checkpoint available, including the 0D ledger.
    auto interrupted = net.cloneCommitted();
    auto partial = state;
    auto guarded = adapter;
    guarded.smooth = [&](double t, const Vector&) { return t <= stops.front(); };
    std::string checkpoint;
    MonolithicState saved;
    bool failed = false;
    try {
        integrateAdaptiveMonolithicBE(*interrupted, partial, 1e-3, stops, 100, guarded, ports,
            cells, scales, bounds, tol, options, pc, [&](const auto&, bool hit) {
                if (hit) {
                    checkpoint = interrupted->checkpointCommitted();
                    saved = partial;
                }
            });
    } catch (const std::runtime_error& e) {
        failed = std::string(e.what()).find("not qualified smooth") != std::string::npos;
    }
    require(failed && !checkpoint.empty() && interrupted->checkpointCommitted() == checkpoint &&
        !interrupted->hasTrial() && partial.x == saved.x && partial.time == stops.front(),
        "model error changed last accepted endpoint");
    if (tiny) {
        CoupledNetwork restart(cfg);
        restart.restoreCommitted(checkpoint);
        const double h = stops[1] - stops[0];
        MonolithicBE shifted(restart, saved, h, adapter, ports, cells,
            ZeroDCoordinates::differentialIncrements);
        const auto root = shifted.solve(shifted.previous(), scales, residualTolerance, options, pc);
        const auto& candidate = root.nonlinear.x;
        const auto physical = shifted.physicalState(candidate);
        const double residual = actualResidual(shifted, candidate);
        auto corrupt = candidate;
        const double ulp = std::nextafter(physical[n + va], INFINITY) - physical[n + va];
        corrupt[n + va] += .25 * ulp;
        if (shifted.physicalState(corrupt) != physical) corrupt[n + va] = candidate[n + va] - .25 * ulp;
        require(shifted.physicalState(corrupt) == physical, "sub-ulp perturbation changed rounded volume");
        bool rejectedIncrement = false;
        try { shifted.accept(restart, saved, corrupt); }
        catch (const std::runtime_error& e) {
            rejectedIncrement = std::string(e.what()) == "monolithic residual gate failed";
        }
        require(rejectedIncrement && !restart.hasTrial() && restart.checkpointCommitted() == checkpoint &&
            saved.x == partial.x && saved.time == partial.time, "sub-ulp storage error escaped residual gate");
        const auto recovered = advanceAdaptiveMonolithicBE(restart, saved, h, adapter, ports,
            cells, scales, {h, h, 0}, tol, options, pc);
        require(recovered.usedIncrements && !recovered.accepted.retries && saved.time == stops[1] &&
            restart.time() == saved.time && !restart.hasTrial() &&
            saved.x == Vector(physical.begin() + n, physical.end()) &&
            restart.committedCellState() == Vector(physical.begin(), physical.begin() + n),
            "roundoff recovery changed the step or published solver coordinates");
        std::cout << "tiny gap=" << h << " residual=" << residual << " ratio=" << recovered.errorRatio
            << " rejected_sub_ulp=" << rejectedIncrement << '\n';
    }
    Vector times, hits;
    double last = state.time, peak = 0.;
    long double drift = 0.;
    std::size_t rejected = 0, iterations = 0;
    const auto whole = run(net, state, 1e-3, stops, 100, [&](const auto& r, bool endpoint) {
        const auto& step = r.accepted.step;
        require(step.startTime == last && step.endTime == state.time && net.time() == state.time &&
            last < state.time && !net.hasTrial() && state.time <= stops.at(hits.size()) &&
            r.errorRatio <= 1., "invalid committed history");
        times.push_back(state.time);
        last = state.time;
        if (endpoint) hits.push_back(last);
        rejected += r.errorRejections;
        iterations += r.accepted.retries - r.errorRejections;
        peak = std::max(peak, r.errorRatio);
        drift = std::max(drift, std::abs(inventory(net, state) - baseline));
    });
    require(hits == stops && whole.stopsReached == stops.size() && whole.steps == times.size() &&
        whole.steps > stops.size() && whole.accuracyRetries == rejected && rejected > 0 &&
        whole.iterationRetries == iterations && whole.peakErrorRatio == peak && drift < 1e-7L,
        "continuous integration diagnostics or inventory");
    // Pause inside an interval after the short second stop, then restart
    // from the serialized network and the saved 0D state and controller.
    const auto budget = std::size_t(std::find(times.begin(), times.end(), stops[1]) - times.begin()) + 2;
    const auto prefix = run(*reference, original, 1e-3, stops, budget);
    require(prefix.steps == budget && prefix.stopsReached == 2 && original.time == times.at(budget-1),
        "step budget did not pause inside interval");
    CoupledNetwork replay(cfg);
    replay.restoreCommitted(reference->checkpointCommitted());
    MonolithicState resumed = original;
    const Vector remaining(stops.begin() + prefix.stopsReached, stops.end());
    std::size_t index = budget;
    const auto suffix = run(replay, resumed, prefix.nextDt, remaining, 100, [&](const auto&, bool) {
        require(resumed.time == times.at(index++), "restart changed accepted times");
    });
    require(index == times.size() && suffix.nextDt == whole.nextDt &&
        suffix.accuracyRetries + prefix.accuracyRetries == whole.accuracyRetries &&
        resumed.x == state.x && resumed.time == stops.back() &&
        replay.checkpointCommitted() == net.checkpointCommitted(), "restart changed joint solution");
    std::cout << "interval steps=" << whole.steps << " stops=" << hits.size()
        << " accuracy_retries=" << rejected << " peak=" << peak << " drift_ml=" << drift << '\n';
}

void adaptiveError() {
    auto cfg = config(Topology::bifurcation);
    for (std::size_t i = 0; i < 3; ++i) {
        cfg["network"][i]["M"] = 3;
        cfg["network"][i]["Pinit"] = 3900. - 40. * i;
    }
    CoupledNetwork net(cfg);
    auto reference = net.cloneCommitted();
    const auto zero = model();
    const auto initial = zero.initial();
    MonolithicState state{initial.time_s, initial.x}, original = state;
    const auto before = net.checkpointCommitted();
    const auto n = net.cellResidualLayout().size();
    Vector cells(n, 1e-5), scales(n + state.x.size(), 10.);
    std::fill_n(scales.begin(), n, 1e-5);
    const auto adapter = residualNetworkAdapter(zero, [](double, const Vector&) { return true; });
    const std::vector<StoragePortBinding> ports{
        storagePort(zero, 1, "a"), storagePort(zero, 3, "b"), storagePort(zero, 4, "b")};
    constexpr auto pc = MonolithicPreconditioner::junctionSparseSchur;
    KrylovOptions options;
    options.relativeLinearTolerance = 1e-8;
    MonolithicTolerances tol{scales, Vector(scales.size(), 1e-6)};
    for (auto& x : tol.absolute) x *= 1e-6;
    auto advance = [&](MonolithicStepControl bounds) {
        return advanceAdaptiveMonolithicBE(net, state, 1e-3, adapter, ports, cells, scales,
            bounds, tol, options, pc);
    };
    auto unchanged = [&] {
        require(net.checkpointCommitted() == before && !net.hasTrial() && state.time == original.time &&
            state.x == original.x, "estimator leaked scratch state");
    };
    tol.absolute.back() = 0.;
    bool invalid = false;
    try { advance({1e-8, 1e-3}); } catch (const std::invalid_argument&) { invalid = true; }
    require(invalid, "zero absolute tolerance");
    unchanged();
    tol.absolute.back() = scales.back() * 1e-6;
    for (const auto bounds : {MonolithicStepControl{1e-8, 1e-3, 0}, MonolithicStepControl{1e-3, 1e-3}}) {
        bool rejected = false;
        try { advance(bounds); } catch (const MonolithicAccuracyError&) { rejected = true; }
        require(rejected, "inaccurate step accepted");
        unchanged();
    }
    auto smaller = net.cloneCommitted();
    auto smallState = state;
    const auto result = advance({1e-8, 1e-3, 12});
    const auto& step = result.accepted;
    require(result.errorRejections > 0 && step.retries == result.errorRejections &&
        step.nextDt <= step.acceptedDt && result.errorRatio <= 1., "adaptive control");
    auto halves = reference->cloneCommitted();
    auto z = original;
    auto fixed = [&](CoupledNetwork& network, MonolithicState& current, double h) {
        MonolithicBE problem(network, current, h, adapter, ports, cells);
        const auto root = problem.solve(problem.previous(), scales, residualTolerance, options, pc);
        problem.accept(network, current, root.nonlinear.x);
    };
    auto pack = [](const CoupledNetwork& network, const MonolithicState& current) {
        auto x = network.committedCellState();
        x.insert(x.end(), current.x.begin(), current.x.end());
        return x;
    };
    const auto start = pack(*reference, original);
    fixed(*reference, original, step.acceptedDt);
    fixed(*halves, z, step.acceptedDt / 2);
    fixed(*halves, z, step.acceptedDt / 2);
    require(net.checkpointCommitted() == reference->checkpointCommitted() && !net.hasTrial() &&
        state.x == original.x && state.time == z.time && step.step.endTime == state.time,
        "adaptive step did not publish the full BE solution");
    const auto full = pack(net, state), fine = pack(*halves, z);
    Vector ratios;
    for (std::size_t k = 0; k < full.size(); ++k)
        ratios.push_back(std::abs(full[k] - fine[k]) /
            (0.5e-6 * (scales[k] + std::max(std::abs(start[k]), std::abs(full[k])))));
    const auto worst = std::max_element(ratios.begin(), ratios.end());
    require(*worst > 0. && std::abs(*worst - result.errorRatio) < 1e-12 &&
        std::size_t(worst - ratios.begin()) == result.limitingComponent, "error ratio mismatch");
    const auto reduced = advanceAdaptiveMonolithicBE(*smaller, smallState, step.acceptedDt / 2,
        adapter, ports, cells, scales, {1e-8, 1e-3}, tol, options, pc);
    const double order = std::log2(result.errorRatio / reduced.errorRatio);
    require(!reduced.accepted.retries && order > 1.8 && order < 2.2, "BE local error order");
    // Make a single 0D storage volume control the next step at nonzero time.
    const auto volume = n + zero.dof("V_a");
    tol.absolute.assign(scales.size(), 1.);
    tol.relative.assign(scales.size(), 0.);
    tol.absolute[volume] = 1e-4;
    const auto storage = advance({1e-8, 1e-3, 12});
    require(storage.limitingComponent == volume && storage.errorRatio > 0. &&
        storage.accepted.step.startTime == original.time && net.time() == state.time,
        "0D storage tolerance did not control step");
    std::cout << "adaptive order=" << order << " volume_ratio=" << storage.errorRatio << '\n';
    std::cout << "adaptive retries=" << step.retries << " dt=" << step.acceptedDt
        << " ratio=" << result.errorRatio << " component=" << result.limitingComponent << '\n';
}

void stepRetry() {
    auto cfg = config(Topology::bifurcation);
    for (std::size_t i = 0; i < 3; ++i) {
        cfg["network"][i]["M"] = 3;
        cfg["network"][i]["Pinit"] = 3900. - 40. * i;
    }
    CoupledNetwork net(cfg);
    auto reference = net.cloneCommitted();
    const auto zero = model();
    const auto initial = zero.initial();
    MonolithicState state{initial.time_s, initial.x}, original = state;
    const auto before = net.checkpointCommitted();
    const auto n = net.cellResidualLayout().size();
    Vector cells(n, 1e-5), scales(n + state.x.size(), 10.);
    std::fill_n(scales.begin(), n, 1e-5);
    const auto adapter = residualNetworkAdapter(zero, [](double, const Vector&) { return true; });
    const std::vector<StoragePortBinding> ports{
        storagePort(zero, 1, "a"), storagePort(zero, 3, "b"), storagePort(zero, 4, "b")};
    constexpr auto pc = MonolithicPreconditioner::junctionSparseSchur;
    KrylovOptions options;
    options.relativeLinearTolerance = 1e-8;
    options.maxNewtonIterations = 1;
    auto advance = [&](MonolithicStepControl control) {
        return advanceMonolithicBE(net, state, 1e-3, adapter, ports, cells, scales, control, options, pc);
    };
    auto unchanged = [&] {
        require(!net.hasTrial() && net.checkpointCommitted() == before &&
            state.time == original.time && state.x == original.x, "failed retry changed accepted state");
    };
    for (auto control : {MonolithicStepControl{1e-8, 1e-3, 0}, MonolithicStepControl{9e-4, 1e-3, 20}}) {
        bool failed = false;
        try { advance(control); } catch (const KrylovConvergenceError&) { failed = true; }
        require(failed, "iteration budget unexpectedly succeeded");
        unchanged();
    }
    bool invalid = false;
    try { advance({2e-3, 3e-3}); } catch (const std::invalid_argument&) { invalid = true; }
    require(invalid, "requested step below minimum silently enlarged");
    unchanged();
    options.maxLinearIterations = 1;
    options.maxNewtonIterations = 20;
    bool exhausted = false;
    try { advance({1e-8, 1e-3, 1}); }
    catch (const KrylovConvergenceError& e) { exhausted = std::string(e.what()).starts_with("GMRES"); }
    require(exhausted, "expected GMRES exhaustion");
    unchanged();
    options.maxLinearIterations = KrylovOptions{}.maxLinearIterations;
    options.maxNewtonIterations = 1;
    const auto result = advance({1e-8, 1e-3, 20});
    require(result.retries && result.acceptedDt == std::ldexp(1e-3, -int(result.retries)) &&
        result.nextDt == result.acceptedDt && result.newtonIterations == 1, "retry schedule");
    MonolithicBE fixed(*reference, original, result.acceptedDt, adapter, ports, cells);
    const auto root = fixed.solve(fixed.previous(), scales, residualTolerance, options, pc);
    fixed.accept(*reference, original, root.nonlinear.x);
    require(net.checkpointCommitted() == reference->checkpointCommitted() && !net.hasTrial() &&
        state.time == original.time && state.x == original.x && result.step.endTime == state.time,
        "retried step differs from direct fixed step");
    const double cap = result.acceptedDt * 1.5;
    options.maxNewtonIterations = 20;
    const auto easy = advanceMonolithicBE(net, state, result.acceptedDt, adapter, ports, cells, scales,
        {1e-8, cap}, options, pc);
    require(!easy.retries && easy.nextDt == cap && easy.step.startTime == original.time &&
        net.time() == state.time, "bounded step growth");
    const auto capped = advance({1e-8, cap});
    require(capped.acceptedDt == cap && capped.nextDt <= cap && net.time() == state.time,
        "requested step exceeded maximum");
    std::cout << "retry count=" << result.retries << " accepted_dt=" << result.acceptedDt << '\n';
}

void refinement() {
    for (std::size_t cells : {3, 5, 8}) {
        refineGrid(cells, true);
        refineGrid(cells, false);
    }
}
} // namespace

int main() try {
    adaptiveInterval(false);
    adaptiveInterval(true);
    adaptiveError();
    stepRetry();
    refinement();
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
