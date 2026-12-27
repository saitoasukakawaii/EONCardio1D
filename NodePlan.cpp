#include "NodePlan.h"
#include "ArteryNode.h"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>

#if defined(HREATS_NODE_PLAN) && defined(_OPENMP)
namespace {
// Relative costs rounded from ADAN timings with a WK3 outlet as the unit.
// Unmeasured junctions use their number of connected vessels as a proxy.
int weight(const NetNode& n, int history) {
    switch (n.nodeType) {
    case NodeBase::TRIFURCATIONS: return 30;
    case NodeBase::ANASTOMOSIS:
    case NodeBase::BIFURCATIONS: return 22;
    case NodeBase::CONJUNCTIONS: return 14;
    case NodeBase::INLET: return 2;
    case NodeBase::OUTLET:
        if (n.boundaryType != NodeBase::STRUCTURETREE) return 1;
        // Only direct sums have a cost proportional to the populated lags.
        return n.partitionedTree ? 3 : 1 + history/256;
    default: return 1;
    }
}
} // namespace
#endif

NodePlan::Bins NodePlan::prepare(const std::vector<NetNode>& nodes, const TimeInfo& clock,
                                const std::vector<std::vector<int>>& vesselBins) {
#if defined(HREATS_NODE_PLAN) && defined(_OPENMP)
    const auto groups = vesselBins.size();
    if (groups < 2 || nodes.size() <= 2) return {};
    const bool same = topology == nodes.data() && nodeCount == nodes.size();
    if (!same) directTrees = std::any_of(nodes.begin(),nodes.end(),[](const NetNode& n) {
        return n.boundaryType==NodeBase::STRUCTURETREE && !n.partitionedTree;
    });
    // Update at geometric intervals, starting with no known pressures.
    // A partitioned kernel or a network without SST needs only one plan.
    const int history = directTrees && clock.stHistory()>=256
                        ? int(std::bit_floor(unsigned(clock.stHistory()))) : 0;
    if (same && historyLength == history && bins.size() == groups) return bins;

    // Longest jobs first. Prefer a neighboring vessel's group on equal load.
    std::size_t vesselCount = 0;
    for (const auto& group : vesselBins) vesselCount += group.size();
    std::vector<std::size_t> owner(vesselCount);
    for (std::size_t g = 0; g < groups; ++g)
        for (int i : vesselBins[g]) owner.at(i) = g;

    std::vector<std::size_t> order(nodes.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
        return weight(nodes[a], history) > weight(nodes[b], history);
    });
    std::vector<std::int64_t> load(groups);
    std::vector<Bin> next(groups);
    for (auto id : order) {
        const auto& n = nodes[id];
        auto g = static_cast<std::size_t>(std::min_element(load.begin(), load.end()) - load.begin());
        const auto& links = n.fatherArteries.empty() ? n.daughterArteries : n.fatherArteries;
        if (!links.empty()) {
            const auto preferred = owner.at(links.front());
            if (load[preferred] == load[g]) g = preferred;
        }
        next[g].push_back(id);
        load[g] += weight(n, history);
    }
    // Keep the weighted assignment, then visit each worker's node records in
    // memory order. This avoids scanning a large topology once per job type.
    for (auto& bin : next) std::sort(bin.begin(), bin.end());
    bins.swap(next);
    topology = nodes.data();
    nodeCount = nodes.size();
    historyLength = history;
    return bins;
#else
    return {};
#endif
}
