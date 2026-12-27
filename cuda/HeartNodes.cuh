#pragma once

#include "HeartTree.h"
#include "HeartCoefficients.h"
#include "DeviceMath.h"
#include "BoundaryConstants.h"
#include "HllFlux.h"

namespace eon::cardio1d::gpu {
struct Prediction { Ends trace; double da, dq; };
template<bool elastic>
__device__ Prediction reconstructCell(Mesh m, Fields f, double dt, int i);
}

namespace eon::cardio1d::gpu::tree {

// A failed graph is never replayed into the host output. Multiple roots may
// fail on the same step, so publish only the first diagnostic.
__device__ void fail(Batch* b, Failure code, int location = -1, int index = -1) {
    if (atomicCAS(&b->failure, int(ok), int(code)) == ok) {
        b->location = location;
        b->badCell = index;
    }
}

__device__ double speed(const End& e, double a) {
    return arterial::speed(a, e.a0, e.beta, e.rho);
}
__device__ double pressure(const End& e, double a) {
    return e.referencePressure + e.beta*(sqrt(a/e.a0)-1.);
}
__device__ double dpda(const End& e, double a) {
    return e.beta/2./sqrt(a*e.a0);
}

// On an elastic face, Phi = (2/3) A c^2. The node that solves an
// endpoint also owns its flux, independently of all internal HLL faces.
__device__ void publish(Fields f, const End& e, bool right, double a, double q, double c) {
    auto& b = f.boundary[e.vessel];
    if (right) { b.ar = a; b.qr = q; }
    else { b.al = a; b.ql = q; }
    f.flux[e.face] = {q,q*(q/a)+(2./3.)*a*(c*c)};
}

__device__ bool windkessel(Terminal& w, Ends prediction, Fields fields, double dt) {
    const End e = w.end;
    double a = prediction.ar;
    const double outgoing = prediction.qr/a + 4.*(speed(e,a)-e.c0);
    if (!(fabs(prediction.qr/a)<speed(e,a)) || !isfinite(w.pc)) return false;
    for (int i = 0; i < maxIterWK3; ++i) {
        const double c = speed(e,a);
        const double u = outgoing-4.*(c-e.c0);
        const double p = pressure(e,a);
        const double q = a*u;
        const double f = p-w.pc-w.r1*q;
        if (!(fabs(u)<c) || !isfinite(f)) return false;
        const double tolerance = 1.e-8 + 1.e-13*fmax(fabs(p),fmax(fabs(w.pc),fabs(w.r1*q)));
        if (fabs(f) <= tolerance) {
            // Same local damping requirement as solveOutletWK3. The
            // characteristic supplies q even when R1 is very small.
            const double tangent = -e.rho*c*c/(a*(c-u));
            const double relaxation = dt/w.compliance*(1./w.r2 + 1./(w.r1-tangent));
            const double nextPc = w.pc + dt/w.compliance*(q-(w.pc-w.distal)/w.r2);
            if (!isfinite(tangent) || !isfinite(relaxation) || relaxation>=2. ||
                !isfinite(nextPc)) return false;
            w.pc = nextPc;
            publish(fields,e,true,a,q,c);
            return true;
        }
        const double df = dpda(e,a)+w.r1*(c-u);
        const double next = a-f/df;
        if (!(next>0.) || !isfinite(next) || next==a) return false;
        a = next;
    }
    return false;
}

__device__ bool inlet(const End& e, Ends prediction, Fields fields, double q) {
    double a = prediction.al;
    const double outgoing = prediction.ql/a - 4.*(speed(e,a)-e.c0);
    if (!(fabs(prediction.ql/a)<speed(e,a)) || !isfinite(q)) return false;
    for (int i = 0; i < maxIterWK3; ++i) {
        const double c = speed(e,a);
        // Match solvePort's flow residual on the subcritical branch.
        const double u = outgoing+4.*(c-e.c0);
        const double f = a*u-q;
        if (!(fabs(u)<c) || !isfinite(f)) return false;
        if (fabs(f)<=NREPSWK3*fmax(fabs(q),a*c)) {
            if (!(fabs(q/a)<c) || !isfinite(pressure(e,a))) return false;
            publish(fields,e,false,a,q,c);
            return true;
        }
        a -= f/(u+c);
        if (!(a>0.) || !isfinite(a)) return false;
    }
    return false;
}

__device__ double elastance(const HeartInput& h, double t, double period) {
    const double time = fmod(t,period);
    double e = 0.;
    if (time <= h.contraction) {
        const double angle = CUDART_PI*time/h.contraction;
        e = .5*(1.-cos(angle));
        if (h.liang2014) e += h.tail*cos(angle/2.);
    } else if (h.liang2014) {
        e = exp(-(time-h.contraction)/h.tau);
    } else if (time <= h.contraction+h.relaxation) {
        e = .5*(1.+cos(CUDART_PI*(time-h.contraction)/h.relaxation));
    }
    return e*EA+EB;
}

__device__ void valve(double dp, double rho, double opening, double closing,
                      double area, double length, double& gate, double& q,
                      double& dg, double& dq) {
    gate = fmax(0.,fmin(1.,gate));
    dg = dp>0. ? (1.-gate)*opening*dp : gate*closing*dp;
    const double effective = gate*area;
    if (effective < 1.e-6) {
        q = dq = 0.;
    } else {
        const double b = .5*rho/(effective*effective);
        const double l = rho*length/effective;
        dq = (dp-b*q*fabs(q))/l;
    }
}

// The five RK stages and the final observation have independent activation
// times. Evaluate their transcendental functions concurrently in one warp.
__device__ void heart(Mesh m, Fields f, Tree tree) {
    __shared__ double activation[rk4N+1];
    auto& state = *tree.state;
    const auto& h = *tree.heart;
    const int lane = threadIdx.x;
    const double dt = state.dt, start = state.time-dt;
    if (lane <= rk4N) {
        const double t = lane == rk4N ? start+dt : start+h.c[lane]*dt;
        activation[lane] = elastance(h,t,tree.controls.period);
    }
    __syncwarp();
    if (lane) return;
    const int root = h.end.vessel;
    const auto prediction = reconstructCell<true>(m,f,dt,m.segments[root].first).trace;
    const double p0 = 10.*pressure(h.end,prediction.al);
    state.p0 = p0;
    double y[5], k[5]{}, dy[5];
#pragma unroll
    for (int j=0; j<5; ++j) y[j]=state.y[j];
#pragma unroll 1
    for (int i=0; i<rk4N; ++i) {
        const double p = activation[i]*(y[2]-v_lv0)*(1.+Kslv*(y[1]-y[4]));
        valve(p_la-p,h.rho,K_avo,K_avc,Aeff_av_max,l_av,y[0],y[1],dy[0],dy[1]);
        // The mitral valve resets its flow before the volume derivative,
        // the aortic valve after it, as in Heart::dydt_heart.
        dy[2] = y[1]-y[4];
        valve(p-p0,h.rho,K_vao,K_vac,Aeff_va_max,l_va,y[3],y[4],dy[3],dy[4]);
#pragma unroll
        for (int j=0; j<5; ++j) {
            k[j] = h.a[i]*k[j]+dt*dy[j];
            y[j] += h.b[i]*k[j];
        }
    }
    state.pressure = activation[rk4N]*(y[2]-v_lv0)*(1.+Kslv*(y[1]-y[4]));
    bool valid = isfinite(state.pressure);
#pragma unroll
    for (int j=0; j<5; ++j) {
        state.y[j] = y[j];
        state.k[j] = k[j];
        state.derivative[j] = dy[j];
        valid = valid && isfinite(y[j]);
    }
    if (!valid || !inlet(h.end,prediction,f,y[4]*1.e-6))
        fail(tree.batch,inletRoot,h.node);
}

// Each fork uses three lanes in a four-lane tile. All decisions are shared
// by the three participants. A different tile may converge in fewer steps.
struct Trio {
    unsigned mask;
    __device__ double parent(double v) const { return __shfl_sync(mask,v,0,4); }
    __device__ double sum(double v) const {
        return parent(v)+__shfl_sync(mask,v,1,4)+__shfl_sync(mask,v,2,4);
    }
    __device__ double maximum(double v) const {
        return fmax(parent(v),fmax(__shfl_sync(mask,v,1,4),__shfl_sync(mask,v,2,4)));
    }
    __device__ bool all(bool condition) const { return __all_sync(mask,condition); }
};

struct Point { double u, a, c, h; };
__device__ Point point(const End& e, double u, double a) {
    const double c = speed(e,a);
    // All three heads have the same 1/(gravity*Lr) factor. It cancels
    // from the equations and from the initial row scaling.
    const double h = (pressure(e,a)+.5*e.rho*(u*u))/e.rho;
    return {u,a,c,h};
}
struct Scales { double u, a, m, h; };
struct Residual { double f, mass, head, merit; bool done; };

__device__ Residual residual(Trio tile, Point x, double sign, double c0, double invariant, Scales s) {
    const double f = x.u+sign*4.*(x.c-c0)-invariant;
    const double m = tile.sum(sign*x.a*x.u);
    const double h = tile.parent(x.h)-x.h;
    const double vf = f*s.u, vm = m*s.m, vh = h*s.h;
    const double merit = tile.sum(vf*vf+vh*vh)+vm*vm;
    constexpr double tolerance = 1.e-13;
    const bool done = tile.all(fabs(vf)<=tolerance && fabs(vm)<=tolerance && fabs(vh)<=tolerance);
    return {f,m,h,merit,done};
}

// Eliminate the three velocity corrections in solveBif's Newton system.
// Let r=dA/A, z=dH_parent. For each characteristic of sign s,
// du = -f-s*c*r, dH = c^2*r+u*du = z+H_parent-H.
// Substitution in the mass row gives one scalar equation for z.
__device__ bool bifurcation(const Branch& b, Mesh m, Fields fields, int lane, double dt) {
    const Trio tile{7u<<(threadIdx.x & ~3u)};
    const auto& e = !lane ? b.parent : lane==1 ? b.first : b.second;
    const auto& s = m.segments[e.vessel];
    const auto pred = reconstructCell<true>(m,fields,dt,s.first+(lane ? 0 : s.count-1)).trace;
    const double a = lane ? pred.al : pred.ar;
    const double u = (lane ? pred.ql : pred.qr)/a;
    const double sign = lane ? -1. : 1.;
    Point x = point(e,u,a);
    const double invariant = u+sign*4.*(x.c-e.c0);
    // Freeze the row and column scales at the initial state.
    const double cu = fmax(fmax(fabs(u),1.),x.c);
    const double ch = fmax(fabs(u)*cu,x.c*x.c);
    Scales scale{1./cu,1./a,
        1./fmax(fabs(tile.sum(sign*a*u)),tile.maximum(a*cu)),
        1./fmax(fabs(tile.parent(x.h)-x.h),fmax(tile.parent(ch),ch))};
    auto f = residual(tile,x,sign,e.c0,invariant,scale);
    int evaluations = 1;
    while (!f.done) {
        const double ac = x.a/x.c;
        const double z = (f.mass-tile.sum(ac*(f.head+(x.u+sign*x.c)*f.f)))/tile.sum(ac);
        const double r = (z+f.head+x.u*f.f)/(x.c*(x.c-sign*x.u));
        double da = x.a*r, du = -f.f-sign*x.c*r;
        bool accepted = false;
        for (int attempt=0; attempt<2 && !accepted; ++attempt) {
            if (attempt) {
                // Same normalized negative-gradient fallback as junction::solve.
                const double gh = f.head*scale.h*scale.h;
                const double pressureRow = tile.sum(gh);
                const double h = lane ? -gh : pressureRow;
                const double mass = sign*f.mass*scale.m*scale.m;
                const double g = f.f*scale.u*scale.u;
                du = -cu*cu*(g+mass*x.a+h*x.u);
                da = -a*a*((sign*x.c*g+h*x.c*x.c)/x.a+mass*x.u);
            }
            const double dU = du*scale.u, dA = da*scale.a;
            const double norm2 = tile.sum(dU*dU+dA*dA);
            if (!(norm2>0.) || !isfinite(norm2)) continue;
            double alpha = attempt ? 1./sqrt(norm2) : norm2>initial_step_bound*initial_step_bound ?
                           initial_step_bound/sqrt(norm2) : 1.;
            for (int ls=0; ls<40 && evaluations<maxIter; ++ls,alpha*=.5) {
                const double at = x.a+alpha*da, ut = x.u+alpha*du;
                if (!tile.all(at>0. && isfinite(at) && isfinite(ut))) continue;
                if (tile.all(at==x.a && ut==x.u)) break;
                const auto y = point(e,ut,at);
                ++evaluations;
                const auto next = residual(tile,y,sign,e.c0,invariant,scale);
                if (isfinite(next.merit) && (next.merit<f.merit || next.done)) {
                    x = y;
                    f = next;
                    accepted = true;
                    break;
                }
            }
        }
        if (!accepted) return false;
    }
    publish(fields,e,!lane,x.a,x.a*x.u,x.c);
    return true;
}

// One writer per physical endpoint. Different kinds of node run in separate
// warps so a long Newton iteration cannot serialize the heart or the outlets.
__device__ void boundaries(Mesh m, Fields f, Tree tree) {
    const int block = blockIdx.x;
    const int forkBlocks = (tree.forks+7)/8;
    if (!block) {
        heart(m,f,tree);
    } else if (block <= forkBlocks) {
        const int i = 8*(block-1)+threadIdx.x/4, lane = threadIdx.x%4;
        if (i<tree.forks && lane<3 && !bifurcation(tree.branches[i],m,f,lane,tree.state->dt))
            fail(tree.batch,forkRoot,tree.branches[i].node);
    } else {
        const int i = 32*(block-forkBlocks-1)+threadIdx.x;
        if (i>=tree.outlets) return;
        auto& w = tree.terminals[i];
        const auto& s = m.segments[w.end.vessel];
        const auto pred = reconstructCell<true>(m,f,tree.state->dt,s.first+s.count-1).trace;
        if (!windkessel(w,pred,f,tree.state->dt))
            fail(tree.batch,wkRoot,w.node);
    }
}

__global__ void interfaces(Mesh m, Fields f, Tree tree, int nodeBlocks) {
    if (tree.state->dt == 0.) return;
    if (blockIdx.x < nodeBlocks) {
        if (threadIdx.x<32) boundaries(m,f,tree);
        return;
    }
    // Each warp covers 31 cells. Lane zero reconstructs its left halo
    // independently. No communication across blocks or vessel ends.
    const unsigned lane = threadIdx.x%32;
    const unsigned warp = (blockIdx.x-nodeBlocks)*(blockDim.x/32)+threadIdx.x/32;
    const unsigned raw = warp*31+lane;
    const unsigned size = static_cast<unsigned>(m.size);
    const auto mask = __ballot_sync(0xffffffffu,raw<=size);
    if (raw>size) return;
    const int i = raw ? raw-1 : 0;
    const auto& s = m.segments[m.owner[i]];
    const auto p = reconstructCell<true>(m,f,tree.state->dt,i);
    const auto t = p.trace;
    const double ar = __shfl_up_sync(mask,t.ar,1);
    const double qr = __shfl_up_sync(mask,t.qr,1);
    if (!lane) return;
    f.da[i] = p.da; f.dq[i] = p.dq;
    f.al[i] = t.al; f.ql[i] = t.ql; f.ar[i] = t.ar; f.qr[i] = t.qr;
    if (i==s.first) return;
    const int h = s.face+(i-s.first);
    const auto flux = hll::evaluateWithK(ar,qr,t.al,t.ql,m.faces[h].k);
    f.flux[h] = {flux.area,flux.momentum};
}

} // namespace eon::cardio1d::gpu::tree
