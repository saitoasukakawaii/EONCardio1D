#pragma once

#include <cstddef>
#include <vector>

// Used only while constructing the network. No Artery retains a view into it.
struct GeometryWorkspace {
    std::vector<double> radius, slope, thickness, thicknessDx;
    std::vector<double> faceRadius, faceSlope, faceThickness, faceThicknessDx, faceArea;

    explicit GeometryWorkspace(std::size_t n)
        : radius(n), slope(n), thickness(n), thicknessDx(n),
          faceRadius(n+1), faceSlope(n+1), faceThickness(n+1),
          faceThicknessDx(n+1), faceArea(n+1) {}
};

// One scratch area per scheduling bin. No value here survives a call to
// reconstructCellBoundaryValue or solverEuler for the current vessel.
struct Workspace {
    struct Reconstruction {
        std::vector<double> dA, dQ, rA, rQ, phirA, phirQ;
        std::vector<double> deltaAdeltaXl, deltaAdeltaXr, deltaQdeltaXl, deltaQdeltaXr;
        std::vector<double> cellAl, cellAr, cellQl, cellQr;

        explicit Reconstruction(std::size_t n)
            : dA(n+1), dQ(n+1), rA(n), rQ(n), phirA(n), phirQ(n),
              deltaAdeltaXl(n), deltaAdeltaXr(n), deltaQdeltaXl(n), deltaQdeltaXr(n),
              cellAl(n), cellAr(n), cellQl(n), cellQr(n) {}
    } reconstruction;

    struct Euler {
        std::vector<double> Asource, Qsource, fluxA, fluxQ, RHSA, RHSQ;

        explicit Euler(std::size_t n)
            : Asource(n), Qsource(n), fluxA(n+1), fluxQ(n+1), RHSA(n), RHSQ(n) {}
    } euler;

    explicit Workspace(std::size_t maxCells) : reconstruction(maxCells), euler(maxCells) {}
};
