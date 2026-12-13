#include "ArteryNode.h"
#include "HllFlux.h"
#include "NodePlan.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Independent long-double reference using the original potential and wave speeds.
void checkFlux(double al, double ql, double ar, double qr) {
    constexpr long double rho = 1060, beta = 53000, a0 = 0.0001L;
    const auto c = [](long double a) { return std::sqrt(beta * std::sqrt(a / a0) / (2*rho)); };
    const auto phi = [](long double a) { return beta * std::pow(a, 1.5L) / (3*rho*std::sqrt(a0)); };
    const long double ul = static_cast<long double>(ql) / al;
    const long double ur = static_cast<long double>(qr) / ar;
    const long double ch = (c(al)+c(ar))/2 - (ur-ul)/8;
    const long double ah = 4*rho*rho*std::pow(ch, 4)*a0/(beta*beta);
    const auto speed = [&](long double a) {
        if (ah <= a || std::abs(ah-a) < 1e-12L*a) return c(a);
        return std::sqrt(ah*a*(phi(ah)-phi(a))/(ah-a))/a;
    };
    const long double sl = ul-speed(al), sr = ur+speed(ar);
    const long double fl = ul*ql+phi(al), fr = ur*qr+phi(ar);
    const auto flux = [&](long double left, long double right, long double jump) {
        if (sl >= 0) return left;
        if (sr < 0) return right;
        return (sr*left-sl*right+sl*sr*jump)/(sr-sl);
    };
    const auto f = hll::evaluate(al, ql, ar, qr, a0, beta, rho);
    const auto close = [](double actual, long double expected, long double scale) {
        return std::isfinite(actual) && std::abs(actual-expected) <= 2e-11L*scale;
    };
    const long double s = std::max(std::abs(sl), std::abs(sr));
    require(close(f.area, flux(ql, qr, ar-al), s*std::max(al, ar)), "HLL area flux");
    // For nearly collapsed vessels the HLL jump can dominate both physical
    // fluxes. Include it in the reference scale, including when it cancels.
    const auto jump = sl < 0 && sr >= 0 ? sl*sr*(qr-ql)/(sr-sl) : 0.0L;
    const auto scale = std::max({fl, fr, std::abs(jump)});
    require(close(f.momentum, flux(fl, fr, qr-ql), scale), "HLL momentum flux");
}

void checkScheduling() {
    std::vector<NetNode> nodes(12);
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        // Cyclic scheduling would put all four expensive jobs on one worker.
        nodes[i].nodeType = i%3 == 0 ? NodeBase::BIFURCATIONS : NodeBase::OUTLET;
        nodes[i].boundaryType = i%3 == 0 ? NodeBase::NONE : NodeBase::WINDKESSEL;
        nodes[i].fatherArteries.push_back(i%3);
    }
    const std::vector<std::vector<int>> groups{{0}, {1}, {2}};
    NodePlan plan;
    TimeInfo clock{};
    clock.tmstps = 16384;
    nodes.back().boundaryType = NodeBase::STRUCTURETREE;
    for (int step : {1, 2, 16385}) {
        clock.step = step;
        const auto bins = plan.prepare(nodes, clock, groups);
#if defined(HREATS_NODE_PLAN) && defined(_OPENMP)
        require(bins.size() == groups.size(), "missing node bins");
        std::vector<int> seen(nodes.size());
        for (const auto& bin : bins) {
            require(std::is_sorted(bin.begin(), bin.end()), "node order");
            int forks = 0;
            for (auto id : bin) {
                ++seen.at(id);
                if (id%3 == 0) ++forks;
            }
            require(forks <= 2, "unbalanced bifurcations");
            if (step == 1) require(forks >= 1, "empty worker");
        }
        require(std::all_of(seen.begin(), seen.end(), [](int count){ return count == 1; }),
                "node must be solved exactly once");
#else
        require(bins.empty(), "expected cyclic fallback");
#endif
    }
}
} // namespace

int main() try {
    for (double a : {1e-24, 1e-6, 1e-4, 1e-2}) {
        checkFlux(a, 0, a, 0);
        checkFlux(a, 0, std::nextafter(a, 1.), 0);
        for (double speed : {-12., -5., -0.1, 0.1, 5., 12.}) {
            checkFlux(a, speed*a, a, speed*a);
            checkFlux(a, speed*a, 0.17*a, -0.025*a);
            checkFlux(0.17*a, -0.025*a, a, speed*a);
        }
    }
    checkScheduling();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
