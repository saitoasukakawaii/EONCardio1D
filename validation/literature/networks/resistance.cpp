// Stream fixed-topology, purely resistive networks to EONCardio0D.
// Input: node count, edge count, Dirichlet count; zero-based endpoints;
// fixed node and pressure pairs; one vector of positive R per solve.
#include <eoncardio0d/cardio.hpp>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace eon::cardio;
int main() try {
    int n, m, k;
    if (!(std::cin >> n >> m >> k) || n < 2 || n > 512 || m < 1 || m > 4096 || k < 1 || k > n)
        throw std::invalid_argument("invalid circuit size");
    Config cfg;
    for (int i=0; i<n; ++i) {
        Node node;
        node.name = "v"+std::to_string(i);
        node.activation = Activation::junction;
        cfg.nodes.push_back(node);
    }
    for (int j=0; j<m; ++j) {
        int a,b;
        if (!(std::cin>>a>>b)) throw std::invalid_argument("missing edge");
        Branch branch;
        branch.name = "e"+std::to_string(j);
        branch.from = cfg.nodes.at(a).name;
        branch.to = cfg.nodes.at(b).name;
        cfg.branches.push_back(branch);
    }
    for (int j=0; j<k; ++j) {
        int i; double p;
        if (!(std::cin>>i>>p) || !std::isfinite(p) || cfg.nodes.at(i).activation == Activation::pressure)
            throw std::invalid_argument("invalid fixed pressure");
        cfg.nodes.at(i).activation=Activation::pressure;
        cfg.nodes.at(i).pext=p;
    }
    std::cout<<std::setprecision(17);
    while (std::cin >> std::ws && !std::cin.eof()) {
        for (auto &b : cfg.branches)
            if (!(std::cin>>b.r) || !(b.r>0) || !std::isfinite(b.r))
                throw std::invalid_argument("missing/invalid resistance");
        const auto state=Network(cfg).initial();
        for (double p : state.p) std::cout<<p<<' ';
        for (double q : state.q) std::cout<<q<<' ';
        std::cout<<std::endl;
    }
} catch(const std::exception &e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
