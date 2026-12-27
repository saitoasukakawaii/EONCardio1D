#pragma once

#include "FiniteVolume.h"
#include <cstdint>

namespace eon::cardio1d::gpu::tree {

// One graph launch spans up to this many accepted time steps. The final
// launch stops at the exact period boundary, even in the middle of a graph.
inline constexpr int capacity = 64;

struct End {
    int vessel, face;
    double a0, beta, c0, rho, referencePressure;
};
struct Branch {
    int node;
    End parent, first, second;
};
struct Terminal {
    int node;
    End end;
    double r1, r2, compliance, distal, pc;
};
struct HeartInput {
    int node;
    End end;
    bool liang2014;
    double rho, contraction, relaxation, tail, tau;
    double a[5], b[5], c[5];
};
struct Controls {
    double period, cfl;
    int cycles, fixedSteps, outputCycles, stride;
};

enum Failure : int { ok, invalidCfl, fixedCfl, clockError, trace, cell, forkRoot, wkRoot, inletRoot };
struct Frame {
    double time, dt, y[5], pressure;
    int cycle, sample;
};
struct Batch {
    int count, samples, failure, location, badCell;
    Frame frames[capacity];
};
struct State {
    std::uint64_t step;
    int cycle;
    double time, dt, p0, pressure, y[5], k[5], derivative[5];
};
struct Tree {
    Controls controls;
    const HeartInput* heart;
    const Branch* branches;
    Terminal* terminals;
    int forks, outlets;
    State* state;
    const int* indices;
    int probes;
    Sample* samples;
    Batch* batch;
};

void initialize(Mesh mesh, Fields fields, Tree tree, cudaStream_t stream);
void enqueue(Mesh mesh, Fields fields, Tree tree, cudaStream_t stream);

} // namespace eon::cardio1d::gpu::tree
