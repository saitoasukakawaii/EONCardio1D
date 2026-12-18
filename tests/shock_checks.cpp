#include <eoncardio1d/ShockPredictor.hpp>
#include <eoncardio1d/CoupledNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include <random>
#include <iostream>
using namespace eon::cardio1d::shockfv;
void check(bool ok) {
    if (!ok)
        throw std::runtime_error("shock regression failed");
}
void closeEnough(double x, double y, double t = 1.e-11) {
    check(std::isfinite(x) && std::abs(x - y) < t);
}
int main() try {
    Law a{.000314, 20005., 0., 1000.}, v{.000314, 333., 0., 1000., true};
    // Only compression activates the switch. The detector is invariant
    // under a velocity offset and a reversal of the vessel orientation.
    for (const Law &m : {a, v}) {
        std::array<U, 5> cells;
        const double c = m.c(m.a0);
        for (int i = 0; i < 5; ++i)
            cells[i] = {m.a0, m.a0 * (3. + .1 * i) * c};
        check(!compression(cells, m));
        cells[4].q = m.a0 * 3.29 * c;
        check(!compression(cells, m));
        cells[4].q = m.a0 * 3.2 * c;
        check(compression(cells, m));
        std::reverse(cells.begin(), cells.end());
        for (auto &x : cells)
            x.q = -x.q + m.a0 * 5. * c;
        check(compression(cells, m));
    }
    for (Law m : {a, v}) {
        U l{1.15 * m.a0, .5 * m.a0}, r{.8 * m.a0, -.1 * m.a0};
        auto z = homogeneous(l, r, m), w = homogeneous({r.a, -r.q}, {l.a, -l.q}, m);
        closeEnough(z.l.q, w.l.q);
        closeEnough(z.l.a, -w.l.a);
        for (double b : {l.a, r.a}) {
            closeEnough(m.sec(b, b), m.c(b) * m.c(b));
            closeEnough(m.sec(b, 1.4 * b), (m.phi(1.4 * b) - m.phi(b)) / (.4 * b), 1e-9);
        }
    }
    // A2: at xi=0 the solution lies in the left fan, where u=c.
    double sonic = .8 * a.c(.001);
    auto flux = homogeneous({.001, 0}, {.0001, 0}, a);
    closeEnough(flux.l.a, .001 * std::pow(.8, 4) * sonic);
    closeEnough(flux.r.q, a.flux({.001 * std::pow(.8, 4), flux.l.a}).q);
    Law b{.000156765, 58725, 3999.66, 1050}, c{.00031353, 587250, 0., 1050};
    auto l = U{1.6 * b.a0, 1.6 * b.a0}, r = U{1.05 * c.a0, 0};
    auto z = connect(l, r, b, c);
    closeEnough(z.l.a, .0002701032581);
    closeEnough(z.r.a, .000337923492952);
    closeEnough(z.l.u(), .555312598616);
    closeEnough(z.r.u(), .443863020117);
    closeEnough(z.l.q, z.r.q, 1e-18);
    closeEnough(b.head(z.l), c.head(z.r));
    auto f = face(l, r, b, c);
    check(f.l.a == f.r.a && f.l.q != f.r.q);
    auto jump = face(z.l, z.r, b, c);
    closeEnough(jump.l.a, z.l.q);
    closeEnough(jump.r.q, c.flux(z.r).q);
    bool rejected = false;
    try {
        connect({l.a, 10 * l.a}, r, b, c);
    } catch (const std::domain_error &) {
        rejected = true;
    }
    check(rejected);
    rejected = false;
    try {
        homogeneous({a.a0, -20 * a.a0}, {a.a0, 20 * a.a0}, a);
    } catch (const std::domain_error &) {
        rejected = true;
    }
    check(rejected);
    for (auto kind : {Flux::ghrHll, Flux::dot, Flux::godunov}) {
        for (double q : {0., 1.e-5, -1.e-5}) {
            auto x = equilibrium(b, q, 12.), y = equilibrium(c, q, 12.);
            auto f = numerical(x, y, b, c, kind);
            closeEnough(f.l.a, q, 1.e-15);
            check(f.l.a == f.r.a);
            closeEnough(f.l.q, b.flux(x).q, 1e-13);
            closeEnough(f.r.q, c.flux(y).q, 1e-13);
        }
    }
    std::mt19937 rng(1218);
    std::uniform_real_distribution<double> dist(-1., 1.);
    for (auto m : {a, v})
        for (int k = 0; k < 3000; ++k) {
            auto state = [&] {
                double x = m.a0 * std::exp(1.5 * dist(rng));
                return U{x, x * dist(rng) * 3 * m.c(x)};
            };
            auto x = state(), y = state();
            auto f = entropyLF(x, y, m);
            auto mid = x + (1 / f.speed) * (m.flux(x) - f.l);
            check(valid(mid));
            double el = energy(x, m), er = energy(y, m);
            double bound = .5 * (el + er - (entropyFlux(y, m) - entropyFlux(x, m)) / f.speed);
            check(energy(mid, m) <= bound + 1.e-11 * (el + er + m.a0 * m.k / m.rho));
        }
    for (auto scheme : {"godunov_piecewise", "ghr_hll", "dot", "entropy_llf", "muscl_llf"}) {
        using namespace eon::cardio1d;
        auto cfg = YAML::Load(R"(
blood: {mu: 0.004, rho: 1060}
solver: {Ccfl: 0.4}
network:
 - {label: parent, sn: 1, tn: 2, L: 0.03, M: 10, R0: 0.004, E: 600000, hR: 0.1, Pd: 9000, inlet: external}
 - {label: d1, sn: 2, tn: 3, L: 0.03, M: 10, R0: 0.003, E: 600000, hR: 0.1, Pd: 9000, outletType: external}
 - {label: d2, sn: 2, tn: 4, L: 0.03, M: 10, R0: 0.003, E: 600000, hR: 0.1, Pd: 9000, outletType: external}
)");
        cfg["solver"]["scheme"] = scheme;
        CoupledNetwork net(cfg);
        check(!net.supportsCellResidual() && !net.supportsLocalTime());
        const auto ck = net.checkpointCommitted();
        const auto dt = .4 * net.maxDt();
        std::array commands{PortCommand{1, Control::outflow, -1.e-6},
                            PortCommand{3, Control::pressure, 9000.},
                            PortCommand{4, Control::pressure, 9000.}};
        auto trial = net.trialStep(dt, commands);
        check(trial.junctions.solves == 2 && std::abs(trial.volumeResidual) < 1.e-16);
        closeEnough(trial.ports[0].outwardVolume, -1.e-6 * dt, 1.e-20);
        net.rollback();
        check(ck == net.checkpointCommitted());
        commands[2].value = -1.e9;
        bool failed = false;
        try {
            net.trialStep(dt, commands);
        } catch (const std::exception &) {
            failed = true;
        }
        check(failed && !net.hasTrial() && net.checkpointCommitted() == ck);
        commands[2].value = 9000;
        auto w = net.trialWindow(5 * dt, commands, .4);
        check(std::abs(w.volumeResidual) < 1.e-16);
        net.commit();
        auto restored = net.cloneCommitted();
        restored->restoreCommitted(net.checkpointCommitted());
        check(restored->committedCellState() == net.committedCellState());
    }
    std::cout << "shock checks passed\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
