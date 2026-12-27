#include "VesselPlan.h"
#include "ConfigValue.h"
#include "eoncardio1d/ShockNetwork.hpp"
#include <climits>
#include <numeric>

VesselPlan::VesselPlan(const YAML::Node& config) {
    const auto backend = config["solver"] ?
        configValue(config["solver"], "backend", std::string("cpu"), "solver") : "cpu";
    if (backend != "cpu" && backend != "cuda")
        throw std::invalid_argument("solver.backend must be cpu or cuda");
    if (backend == "cuda") {
#ifndef EONCARDIO1D_HAS_CUDA
        throw std::invalid_argument("CUDA backend unavailable. Rebuild with -DEONCARDIO1D_ENABLE_CUDA=ON");
#else
        if (config["solver"]["scheme"].as<std::string>("legacy") != "legacy")
            throw std::invalid_argument("CUDA requires solver.scheme: legacy");
#endif
    }
    const auto net = config["network"];
    if (!net.IsSequence() || net.size() == 0 || net.size() > INT_MAX)
        throw std::invalid_argument("Expected a nonempty vessel network");

    std::vector<VesselMesh> meshes;
    meshes.reserve(net.size());
    for (const auto& node : net) meshes.push_back(Artery::readMesh(node));
    partition(meshes, backend == "cpu");

    storage = std::make_unique<NetworkStorage>(meshes, bins);
    const auto longest = std::max_element(meshes.begin(), meshes.end(),
        [](const VesselMesh& a, const VesselMesh& b) { return a.M < b.M; });
    GeometryWorkspace geometry(longest->M);
    owners.reserve(net.size());
    vessels.reserve(net.size());
    // Keep the logical order used by nodes, tuning and output.
    for (std::size_t i = 0; i < net.size(); ++i) {
        owners.push_back(std::make_unique<Artery>(config, net[i], *storage, i, geometry));
        vessels.push_back(owners.back().get());
    }
    if(config["solver"] && config["solver"]["scheme"]){
        if(auto method=eon::cardio1d::shockfv::options(config))
            eon::cardio1d::shockfv::initialize(config,vessels,*storage,*method);
    }
#ifdef EONCARDIO1D_HAS_CUDA
    if (backend == "cuda") {
        for (const auto* v : vessels) {
            if (v->cslReconstruction || v->womersley || (v->visco && v->visco->kelvinVoigt))
                throw std::invalid_argument(v->name +
                    ": characteristic_csl, Womersley and Kelvin-Voigt require solver.backend: cpu");
        }
        device = eon::cardio1d::makeCudaStepper(vessels, *storage);
    }
#endif
}

// Legacy tuneWK callers supply an already initialized network.
VesselPlan::VesselPlan(Artery** existing, int n) {
    if (!existing || n <= 0) throw std::invalid_argument("Expected a nonempty vessel network");
    vessels.assign(existing, existing + n);
    std::vector<VesselMesh> meshes;
    meshes.reserve(n);
    for (auto* v : vessels) {
        if (!v || v->M < 1) throw std::invalid_argument("Invalid vessel in plan");
        meshes.push_back({v->M, v->Length, v->dx});
    }
    partition(meshes);
}

void VesselPlan::partition(std::span<const VesselMesh> meshes, bool cpuWorkspace) {
    count = static_cast<int>(meshes.size());
#ifdef _OPENMP
    groups = std::max(1, std::min(omp_get_max_threads(), count));
#endif
    bins.resize(groups);
    std::vector<long long> load(groups, 0);
    std::vector<int> order(count);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [meshes](int i, int j) {
        return meshes[i].M > meshes[j].M;
    });
    for (int i : order) {
        const auto g = std::min_element(load.begin(), load.end()) - load.begin();
        bins[g].push_back(i);
        load[g] += meshes[i].M;
    }

    if (!cpuWorkspace) return;
    // The first vessel is the longest in each nonempty bin. A worker may
    // execute multiple bins if the runtime supplies fewer threads than requested.
    workspaces.reserve(groups);
    for (const auto& bin : bins) workspaces.emplace_back(meshes[bin.front()].M);
}
