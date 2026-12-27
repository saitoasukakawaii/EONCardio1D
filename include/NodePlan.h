#pragma once

#include <cstddef>
#include <span>
#include <vector>

struct NetNode;
struct TimeInfo;

// Only indices are reordered. NetNode objects and their original IDs stay put.
class NodePlan {
public:
    using Bin = std::vector<std::size_t>;
    using Bins = std::span<const Bin>;

    Bins prepare(const std::vector<NetNode>& nodes, const TimeInfo& clock,
                 const std::vector<std::vector<int>>& vesselBins);

private:
    const NetNode* topology = nullptr;
    std::size_t nodeCount = 0;
    int historyLength = 0;
    bool directTrees = false;
    std::vector<Bin> bins;
};
