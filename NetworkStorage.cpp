#include "NetworkStorage.h"
#include <climits>
#include <stdexcept>

NetworkStorage::NetworkStorage(std::span<const VesselMesh> meshes,
                               const std::vector<std::vector<int>>& bins)
    : layout(meshes.size()) {
    std::size_t nc = 0, nf = 0, assigned = 0;
    for (const auto& bin : bins) {
        for (int id : bin) {
            auto& v = layout.at(id);
            if (v.mesh.M != 0) throw std::invalid_argument("Duplicate vessel in plan");
            const auto& mesh = meshes[id];
            if (mesh.M < 1 || mesh.M >= INT_MAX)
                throw std::invalid_argument("Invalid vessel mesh size");
            const auto n = static_cast<std::size_t>(mesh.M);
            // Every vessel has its own two boundary faces, including at junctions.
            if (n + 1 > faces.front().max_size() - nf)
                throw std::length_error("Network grid exceeds addressable storage");
            v = {mesh, nc, nf};
            nc += n;
            nf += n + 1;
            ++assigned;
        }
    }
    if (assigned != layout.size()) throw std::invalid_argument("Incomplete vessel plan");
    for (auto& field : cells) field.resize(nc);
    for (auto& field : faces) field.resize(nf);
}
