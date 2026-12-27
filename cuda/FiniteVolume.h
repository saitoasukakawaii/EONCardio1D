#pragma once

#include <cuda_runtime_api.h>
#include "eoncardio1d/CuffLaw.hpp"

namespace eon::cardio1d::gpu {

// Offsets refer to the packed NetworkStorage fields, never to node order.
// Every segment has M+1 distinct faces, even across a bifurcation.
enum class Law : int { artery, balanced, vein, cuff };
struct Segment {
    int first, face, count;
    double dx, rho, friction;
    Law law;
    bool mc, visco;
    CuffLaw cuff;
    double invDx, invRho;
};
struct Material {
    double a0, beta, db, dk;
    double k; // elastic wave law c^2 = k sqrt(A)
};
struct Ends {
    double al, ql, ar, qr;
};
struct Report {
    Ends predicted;
    unsigned long long maxSpeedBits;
    // Zero or count - index, so atomicMax retains the first bad cell.
    int error, traceError;
    double nextDt; // only report zero holds the network-wide predictor step
};
struct Flux {
    double a, q;
};
struct Sample {
    double a, q, u, c, previous;
};
struct Row {
    double l, d, r, rhs;
};

struct Mesh {
    int size, vessels, longestVisco;
    const int* owner;
    const Segment* segments;
    const Material *cells, *faces;
    const double* cv;
};
struct Fields {
    double *a, *q, *u, *c, *da, *dq, *al, *ql, *ar, *qr;
    double *external, *previous;
    Flux* flux;
    Report* reports;
    Ends* boundary;
    Row *rows, *scratch;
};

void predict(Mesh mesh, Fields fields, double dt, cudaStream_t stream);
void predictNext(Mesh mesh, Fields fields, double cfl, cudaStream_t stream);
void correct(Mesh mesh, Fields fields, double dt, cudaStream_t stream);
void gather(Mesh mesh, Fields fields, const int* indices, Sample* samples,
            int count, cudaStream_t stream);

} // namespace eon::cardio1d::gpu
