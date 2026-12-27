#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

struct VesselMesh {
    int M;
    double length;
    double dx;
};

// Field lengths are fixed before the first Artery borrows a slice. Each field
// has its own allocation, with adjacent slices in the order used by a worker.
class NetworkStorage {
public:
    enum class Cell {
        x0, A0, beta, dbetadx, dbetaDivideSqrtA0dx,
        Pext, Aold, Qold, U, P, c, WSS,
        deltaA, deltaQ, cellAl_hat, cellAr_hat, cellQl_hat, cellQr_hat,
        count
    };
    enum class Face {
        xInterface, A0Interface, c0Interface, betaInterface,
        dbetadxInterface, dbetaDivideSqrtA0dxInterface,
        count
    };

    NetworkStorage(std::span<const VesselMesh> meshes,
                   const std::vector<std::vector<int>>& bins);
    NetworkStorage(const NetworkStorage&) = delete;
    NetworkStorage& operator=(const NetworkStorage&) = delete;

    const VesselMesh& mesh(std::size_t id) const { return layout.at(id).mesh; }

    // Bulk transfers use the same bin ordering as the per-vessel spans.
    std::span<double> field(Cell f) { return cells.at(static_cast<std::size_t>(f)); }
    std::span<double> field(Face f) { return faces.at(static_cast<std::size_t>(f)); }

    std::span<double> field(std::size_t id, Cell f) {
        const auto& v = layout.at(id);
        return std::span(cells.at(static_cast<std::size_t>(f))).subspan(v.cell, v.mesh.M);
    }
    std::span<double> field(std::size_t id, Face f) {
        const auto& v = layout.at(id);
        return std::span(faces.at(static_cast<std::size_t>(f))).subspan(v.face, v.mesh.M + 1);
    }

private:
    struct Layout {
        VesselMesh mesh{};
        std::size_t cell = 0;
        std::size_t face = 0;
    };
    std::vector<Layout> layout;
    std::array<std::vector<double>, static_cast<std::size_t>(Cell::count)> cells;
    std::array<std::vector<double>, static_cast<std::size_t>(Face::count)> faces;
};
