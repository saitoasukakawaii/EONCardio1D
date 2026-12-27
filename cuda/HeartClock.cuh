#pragma once

#include "HeartNodes.cuh"
#include <cfloat>

namespace eon::cardio1d::gpu::tree {

// Same clock as VesselPlan::advanceClock. A zero dt disables the unused
// suffix of the last graph, including the predictor and the node solves.
__device__ void advance(State& s, Batch* b, const Controls& c, double limit) {
    if (b->failure || s.cycle == c.cycles) { s.dt = 0.; return; }
    const bool fixed = c.fixedSteps != 0;
    if (!(limit>0.) || !isfinite(limit)) {
        fail(b,invalidCfl);
        s.dt = 0.;
        return;
    }
    if (fixed && s.dt>limit) {
        fail(b,fixedCfl);
        s.dt = 0.;
        return;
    }
    const double dt = fixed ? s.dt : (s.step<10 ? .2 : c.cfl)*limit;
    const double end = (s.cycle+1.)*c.period;
    ++s.step;
    const double next = fixed ? s.step*dt : s.time+dt;
    const bool complete = fixed ? s.step%c.fixedSteps == 0 : next>=end-8.*DBL_EPSILON*end;
    const double time = complete ? end : next;
    if (!isfinite(time) || time<=s.time) {
        fail(b,clockError);
        s.dt = 0.;
        return;
    }
    s.dt = !fixed && complete ? end-s.time : dt;
    s.time = time;
    if (complete) ++s.cycle;
}

constexpr int clockThreads = 128;

// Commit one step, gather its probes only if due, and prepare the next dt.
// The first invocation only reduces the initial host-provided wave speeds.
template<bool first>
__global__ void finish(Mesh m, Fields f, Tree tree, int slot) {
    auto& state = *tree.state;
    if (!first && state.dt == 0.) return;
    const int lane = threadIdx.x;
    auto* batch = tree.batch;
    const int prior = slot ? batch->samples : 0;
    const auto& c = tree.controls;
    const bool sample = !first && state.cycle>=c.outputCycles && state.step%c.stride==0;
    if (sample) {
        for (int j=lane; j<tree.probes; j+=clockThreads) {
            const int i = tree.indices[j];
            tree.samples[prior*tree.probes+j] = {f.a[i],f.q[i],f.u[i],f.c[i],0.};
        }
    }
    double bound = CUDART_INF;
    for (int k=lane; k<m.vessels; k+=clockThreads) {
        auto& report = f.reports[k];
        const auto& segment = m.segments[k];
        if (report.traceError) fail(batch,trace,k,segment.count-report.traceError);
        if (report.error) fail(batch,cell,k,segment.count-report.error);
        const double speed = __longlong_as_double(report.maxSpeedBits);
        bound = fmin(bound,segment.dx/speed);
        if (state.cycle<c.cycles) report.maxSpeedBits = 0;
    }
    __shared__ double warp[clockThreads/32];
    for (int d=16; d; d/=2) bound = fmin(bound,__shfl_down_sync(0xffffffffu,bound,d));
    if (lane%32==0) warp[lane/32] = bound;
    __syncthreads();
    if (lane) return;
#pragma unroll
    for (int j=1; j<clockThreads/32; ++j) bound = fmin(bound,warp[j]);
    if (!first) {
        auto& record = batch->frames[slot];
        record.time = state.time;
        record.dt = state.dt;
        record.cycle = state.cycle;
        record.sample = sample ? prior : -1;
        record.pressure = state.pressure;
#pragma unroll
        for (int j=0; j<5; ++j) record.y[j] = state.y[j];
        batch->samples = prior+int(sample);
        batch->count = slot+1;
    }
    advance(state,batch,c,bound);
    f.reports[0].nextDt = state.dt;
}

} // namespace eon::cardio1d::gpu::tree
