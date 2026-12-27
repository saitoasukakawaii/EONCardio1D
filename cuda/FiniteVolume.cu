#include <cuda_runtime.h>
#include <math_constants.h>
#include <climits>
#include "FiniteVolume.h"
#include "HllFlux.h"
#include "HeartClock.cuh"
#include "VeinLaw.h"
#include "limiters.h"

namespace eon::cardio1d::gpu {
namespace {
constexpr int threads = 128;

__device__ double wave(const Segment& s, Material m, double a) {
    if (s.law == Law::vein) return vein::speed(a, m.a0, m.beta, s.rho);
    if (s.law == Law::cuff) return s.cuff.speed(a, m.a0, s.rho);
    return arterial::speed(a, m.a0, m.beta, s.rho);
}

__device__ double phi(const Segment& s, Material m, double a) {
    if (s.law == Law::vein) return vein::phi(a, m.a0, m.beta, s.rho);
    if (s.law == Law::cuff) return s.cuff.phi(a, m.a0, s.rho);
    return arterial::phi(a, m.a0, m.beta, s.rho);
}

__device__ double momentum(const Segment& s, Material m, double a, double q) {
    return q*q/a + phi(s, m, a);
}

template<bool elastic>
__device__ double faceMomentum(const Segment& s, Material m, double a, double q) {
    if (elastic) return q*(q/a)+(2./3.)*a*(m.k*sqrt(a));
    return momentum(s,m,a,q);
}

__device__ double pressure(const Segment& s, Material m, double a, double external) {
    if (s.law == Law::vein) return vein::pressure(a, m.a0, m.beta);
    if (s.law == Law::cuff) return external + s.cuff.pressure(a, m.a0);
    return m.beta*(sqrt(a/m.a0)-1.);
}

__device__ double faceArea(const Segment& s, Material m, double p, double external) {
    if (s.law == Law::vein) return m.a0*vein::ratioFromPressure(p/m.beta);
    if (s.law == Law::cuff) return s.cuff.area(p-external, m.a0);
    const double r = 1.+p/m.beta;
    return r > 0. && isfinite(r) ? m.a0*r*r : CUDART_NAN;
}

__device__ double faceExternal(const Segment& s, Fields f, int j) {
    if (s.law != Law::cuff) return 0.;
    const double* p = f.external+s.first;
    if (!j) return p[0];
    if (j == s.count) return p[j-1];
    return .5*(p[j-1]+p[j]);
}

__device__ double limitedField(const Segment& s, Mesh m, Fields f, int i) {
    if (s.law == Law::artery) return f.a[i];
    return pressure(s, m.cells[i], f.a[i], s.law == Law::cuff ? f.external[i] : 0.);
}

struct Slopes { double left, right, center; };

template<bool elastic>
__device__ Slopes slopes(const Segment& s, double dl, double dr) {
    if (s.mc) {
        const double x = mcIncrement(dl,dr)/s.dx;
        return {x,x,x};
    }
    const double ratio = fabs(dr)<1.e-22 ? (dl>0. ? INT_MAX : -INT_MAX) : dl/dr;
    const double half = .5*superbee(ratio);
    constexpr double plus = 1.+kappaMUSCL, minus = 1.-kappaMUSCL;
    if (elastic) {
        const double scale = half*s.invDx;
        return {scale*(plus*dl+minus*dr), scale*(minus*dl+plus*dr), scale*(dl+dr)};
    }
    return {half*(plus*dl + minus*dr)/s.dx, half*(minus*dl + plus*dr)/s.dx,
            half*(dl+dr)/s.dx};
}

template<bool elastic>
__device__ double source(const Segment& s, Material m, double a, double q) {
    if (elastic)
        return s.friction*(q/a)+a*s.invRho*(m.db-2./3.*sqrt(a)*m.dk);
    return s.friction*q/a + a/s.rho*(m.db - 2./3.*sqrt(a)*m.dk);
}

} // namespace

// One predictor per cell, including the two end cells. Neighbours are selected
// in local coordinates: a one-cell segment has two zero differences.
template<bool elastic>
__device__ Prediction reconstructCell(Mesh m, Fields f, double dt, int i) {
    const int k = m.owner[i];
    const auto& s = m.segments[k];
    const int j = i-s.first;
    const bool last = j+1 == s.count;
    const Material l = m.faces[s.face+j], r = m.faces[s.face+j+1];
    const double a = f.a[i], q = f.q[i];
    if (!elastic && s.visco) f.previous[i] = a;
    const double center = elastic ? a : limitedField(s,m,f,i);
    const Slopes da = slopes<elastic>(s, j ? center-(elastic ? f.a[i-1] : limitedField(s,m,f,i-1)) : 0.,
                            last ? 0. : (elastic ? f.a[i+1] : limitedField(s,m,f,i+1))-center);
    const Slopes dq = slopes<elastic>(s, j ? q-f.q[i-1] : 0., last ? 0. : f.q[i+1]-q);
    const double xl = center-.5*s.dx*da.left, xr = center+.5*s.dx*da.right;
    const double ql = q-.5*s.dx*dq.left, qr = q+.5*s.dx*dq.right;
    Ends t;
    if (elastic || s.law == Law::artery) {
        const double half = .5*(elastic ? dt*s.invDx : dt/s.dx);
        const double flux = faceMomentum<elastic>(s,r,xr,qr)-faceMomentum<elastic>(s,l,xl,ql);
        t = {xl-half*(qr-ql), ql-half*flux+.5*dt*source<elastic>(s,l,xl,ql),
             xr-half*(qr-ql), qr-half*flux+.5*dt*source<elastic>(s,r,xr,qr)};
    } else {
        const double pl = faceExternal(s,f,j), pr = faceExternal(s,f,j+1);
        const double al = faceArea(s,l,xl,pl), ar = faceArea(s,r,xr,pr);
        const double half = .5*dt/s.dx;
        const double changeA = -half*(qr-ql);
        const double changeQ = -half*(qr*qr/ar-ql*ql/al+a/s.rho*(xr-xl))+.5*dt*s.friction*q/a;
        if (!isfinite(al) || !isfinite(ar))
            atomicMax(&f.reports[k].traceError, s.count-j);
        if (al+changeA>0. && ar+changeA>0. && a+changeA>0. &&
            (s.law != Law::cuff || (al+changeA<s.cuff.wall.limit()*l.a0 &&
                                     ar+changeA<s.cuff.wall.limit()*r.a0))) {
            t = {al+changeA, ql+changeQ, ar+changeA, qr+changeQ};
        } else {
            t = {faceArea(s,l,center,pl), q, faceArea(s,r,center,pr), q};
        }
    }
    if (!(t.al>0.) || !(t.ar>0.) || !isfinite(t.al) || !isfinite(t.ar)
        || !isfinite(t.ql) || !isfinite(t.qr))
        atomicMax(&f.reports[k].traceError, s.count-j);
    return {t,da.center,dq.center};
}

namespace {
__global__ void reconstruct(Mesh m, Fields f, double dt) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= m.size) return;
    if (dt == 0.) dt = f.reports[0].nextDt;
    const int k = m.owner[i];
    const auto& s = m.segments[k];
    const int j = i-s.first;
    const bool last = j+1 == s.count;
    const auto p = reconstructCell<false>(m,f,dt,i);
    const auto t = p.trace;
    f.da[i] = p.da;
    f.dq[i] = p.dq;
    f.al[i] = t.al; f.ql[i] = t.ql; f.ar[i] = t.ar; f.qr[i] = t.qr;
    if (!j) {
        f.reports[k].predicted.al = t.al;
        f.reports[k].predicted.ql = t.ql;
    }
    if (last) {
        f.reports[k].predicted.ar = t.ar;
        f.reports[k].predicted.qr = t.qr;
    }
}

// The host remains authoritative for the startup ramp, period clipping and
// CFL rejection. A different host dt simply invalidates this prediction.
__global__ void estimateStep(Mesh m, Fields f, double cfl) {
    __shared__ double limit[threads];
    const int lane = threadIdx.x;
    double bound = CUDART_INF;
    for (int k = lane; k < m.vessels; k += threads) {
        const double speed = __longlong_as_double(f.reports[k].maxSpeedBits);
        bound = fmin(bound,m.segments[k].dx/speed);
    }
    limit[lane] = bound;
    __syncthreads();
    for (int d = threads/2; d; d /= 2) {
        if (lane < d) limit[lane] = fmin(limit[lane],limit[lane+d]);
        __syncthreads();
    }
    if (!lane) f.reports[0].nextDt = cfl*limit[0];
}

__device__ Flux hllFlux(const Segment& s, Material m, double al, double ql, double ar, double qr) {
    const bool collapsible = s.law == Law::cuff || s.law == Law::vein;
#ifdef HREATS_HLL_ALGEBRA
    if (!collapsible) {
        const auto flux = hll::evaluate(al,ql,ar,qr,m.a0,m.beta,s.rho);
        return {flux.area, flux.momentum};
    }
#endif
    const double ul = ql/al, ur = qr/ar;
    const double cl = wave(s,m,al), cr = wave(s,m,ar);
    double sl = ul-cl, sr = ur+cr;
    if (collapsible) {
        sl = fmin(sl,ur-cr);
        sr = fmax(ul+cl,sr);
    } else {
        const double ch = .5*(cr+cl)-.125*(ur-ul);
        const double ah = arterial::areaFromSpeed(ch,m.a0,m.beta,s.rho);
        if (ah>al) sl = ul-sqrt(ah*al/(ah-al)*(phi(s,m,ah)-phi(s,m,al)))/al;
        if (ah>ar) sr = ur+sqrt(ah*ar/(ah-ar)*(phi(s,m,ah)-phi(s,m,ar)))/ar;
    }
    if (sl>=0.) return {ql,momentum(s,m,al,ql)};
    if (sr>=0.) return {(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl),
        (sr*momentum(s,m,al,ql)-sl*momentum(s,m,ar,qr)+sl*sr*(qr-ql))/(sr-sl)};
    return {qr,momentum(s,m,ar,qr)};
}

// Write each flux exactly once. Both neighbouring updates consume this value.
__global__ void fluxes(Mesh m, Fields f) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= m.size) return;
    const int k = m.owner[i];
    const auto& s = m.segments[k];
    const int j = i-s.first, h = s.face+j;
    if (!j) {
        const Ends b = f.boundary[k];
        f.flux[h] = {b.ql, momentum(s,m.faces[h],b.al,b.ql)};
        f.flux[h+s.count] = {b.qr, momentum(s,m.faces[h+s.count],b.ar,b.qr)};
    } else {
        f.flux[h] = hllFlux(s,m.faces[h],f.ar[i-1],f.qr[i-1],f.al[i],f.ql[i]);
    }
}

template<bool elastic = false>
__device__ void diagnose(Mesh m, Fields f, int i, int k, const Segment& s, double a, double q) {
    const double u = q/a, c = elastic ? sqrt(m.cells[i].k*sqrt(a)) : wave(s,m.cells[i],a);
    double speed = fabs(u)+c;
    f.u[i] = u;
    f.c[i] = c;
    if (!(a>0.) || !isfinite(a) || !(speed>0.) || !isfinite(speed) ||
        (!elastic && s.law == Law::cuff && !(a/m.cells[i].a0<s.cuff.wall.limit()))) {
        atomicMax(&f.reports[k].error, s.count-(i-s.first));
        speed = 0.;
    }
    // Positive finite IEEE doubles have the same order as unsigned integers.
    // A complete warp inside one segment needs only one atomic operation.
    const unsigned mask = __activemask();
    if (elastic && mask == 0xffffffffu) {
        // A warp may cross multiple short segments. Only its first lane
        // and the first cell of each new vessel contribute to the atomics.
        const int lane = threadIdx.x%32;
        for (int d=16; d; d/=2) {
            const double other = __shfl_down_sync(mask,speed,d);
            if (lane+d<32 && i+d<s.first+s.count) speed = fmax(speed,other);
        }
        if (lane && i!=s.first) return;
    } else if (mask == 0xffffffffu && __shfl_sync(mask,k,0) == __shfl_sync(mask,k,31)) {
        for (int d = 16; d; d /= 2) speed = fmax(speed,__shfl_down_sync(mask,speed,d));
        if (threadIdx.x%32) return;
    }
    atomicMax(&f.reports[k].maxSpeedBits, static_cast<unsigned long long>(__double_as_longlong(speed)));
}

template<bool elastic = false>
__global__ void update(Mesh m, Fields f, double dt, const tree::Batch* batch) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= m.size) return;
    if (elastic && batch->failure) return;
    if (dt == 0.) dt = f.reports[0].nextDt;
    if (dt == 0.) return;
    const int k = m.owner[i];
    const auto& s = m.segments[k];
    const int j = i-s.first, h = s.face+j;
    const Flux fl = f.flux[h], fr = f.flux[h+1];
    const double a = f.a[i], q = f.q[i];
    double rhs;
    if (elastic || s.law == Law::artery) {
        const Material cell = m.cells[i];
        const double u = elastic ? f.u[i] : q/a;
        const double c = elastic ? f.c[i] : wave(s,cell,a);
        const double as = a-.5*dt*f.dq[i];
        const double qs = q+.5*dt*(-(-u*u+c*c)*f.da[i]-2.*u*f.dq[i]+s.friction*u
                                  +(elastic ? a*s.invRho : a/s.rho)*(cell.db-sqrt(a)*cell.dk));
        rhs = (elastic ? -(fr.q-fl.q)*s.invDx : -(fr.q-fl.q)/s.dx) + s.friction*qs/as
            + (elastic ? as*s.invRho : as/s.rho)*(cell.db - 2./3.*sqrt(as)*cell.dk);
    } else {
        const Material l = m.faces[h], r = m.faces[h+1];
        const double pl = faceExternal(s,f,j), pr = faceExternal(s,f,j+1);
        const double am = .5*(f.al[i]+f.ar[i]), qm = .5*(f.ql[i]+f.qr[i]);
        double geometry = 0.;
        if (l.a0!=r.a0 || l.beta!=r.beta || pl!=pr) {
            const double p = .5*(pressure(s,l,f.al[i],pl)+pressure(s,r,f.ar[i],pr));
            geometry = phi(s,r,faceArea(s,r,p,pr))-phi(s,l,faceArea(s,l,p,pl));
        }
        rhs = (geometry-(fr.q-fl.q))/s.dx + s.friction*qm/am;
    }
    const double nextA = a+dt*(elastic ? -(fr.a-fl.a)*s.invDx : -(fr.a-fl.a)/s.dx);
    const double nextQ = q+dt*rhs;
    f.a[i] = nextA;
    f.q[i] = nextQ;
    if (elastic || !s.visco) diagnose<elastic>(m,f,i,k,s,nextA,nextQ);
}

// Crank-Nicolson diffusion with the same end rows as Artery::solveVisco.
// Parallel cyclic reduction doubles the spacing of remaining off-diagonals
// on every pass. Segment bounds also handle non-power-of-two lengths.
__global__ void setupRows(Mesh m, Fields f, double dt) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= m.size) return;
    const auto& s = m.segments[m.owner[i]];
    if (!s.visco) return;
    const int j = i-s.first;
    const double c = dt*m.cv[i]/2./s.dx/s.dx;
    const double l = j ? c : 0., r = j+1<s.count ? c : 0.;
    const double rhs = (j ? l*f.q[i-1] : 0.) + (1.-(l+r))*f.q[i] +
                       (j+1<s.count ? r*f.q[i+1] : 0.);
    f.rows[i] = {-l,1.+(l+r),-r,rhs};
}

__global__ void eliminate(Mesh m, Fields f, int stride, bool finalPass) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= m.size) return;
    const int k = m.owner[i];
    const auto& s = m.segments[k];
    if (!s.visco) return;
    const int j = i-s.first;
    Row row = f.rows[i];
    if (j >= stride) {
        const Row left = f.rows[i-stride];
        const double factor = -row.l/left.d;
        row.l = factor*left.l;
        row.d += factor*left.r;
        row.rhs += factor*left.rhs;
    }
    if (s.count-j > stride) {
        const Row right = f.rows[i+stride];
        const double factor = -row.r/right.d;
        row.r = factor*right.r;
        row.d += factor*right.l;
        row.rhs += factor*right.rhs;
    }
    if (finalPass) {
        const double q = row.rhs/row.d;
        f.q[i] = q;
        diagnose(m,f,i,k,s,f.a[i],q);
    } else f.scratch[i] = row;
}
// Pressure is still evaluated by the host output code. A viscoelastic
// pressure sample also needs the area from the beginning of this step.
__global__ void gatherOutput(Mesh m, Fields f, const int* indices, Sample* samples, int count) {
    const int j = blockIdx.x*blockDim.x + threadIdx.x;
    if (j >= count) return;
    const int i = indices[j];
    const double previous = m.segments[m.owner[i]].visco ? f.previous[i] : 0.;
    samples[j] = {f.a[i],f.q[i],f.u[i],f.c[i],previous};
}
} // namespace

void gather(Mesh m, Fields f, const int* indices, Sample* samples, int count, cudaStream_t stream) {
    gatherOutput<<<1+(count-1)/threads,threads,0,stream>>>(m,f,indices,samples,count);
}

void predict(Mesh m, Fields f, double dt, cudaStream_t stream) {
    reconstruct<<<1+(m.size-1)/threads,threads,0,stream>>>(m,f,dt);
}

void predictNext(Mesh m, Fields f, double cfl, cudaStream_t stream) {
    estimateStep<<<1,threads,0,stream>>>(m,f,cfl);
    predict(m,f,0.,stream);
}

void correct(Mesh m, Fields f, double dt, cudaStream_t stream) {
    const int blocks = 1+(m.size-1)/threads;
    fluxes<<<blocks,threads,0,stream>>>(m,f);
    update<false><<<blocks,threads,0,stream>>>(m,f,dt,nullptr);
    if (m.longestVisco) {
        setupRows<<<blocks,threads,0,stream>>>(m,f,dt);
        for (int stride = 1;; stride *= 2) {
            const bool last = stride >= m.longestVisco-stride;
            eliminate<<<blocks,threads,0,stream>>>(m,f,stride,last);
            if (last) break;
            Row* tmp = f.rows;
            f.rows = f.scratch;
            f.scratch = tmp;
        }
    }
}

void tree::initialize(Mesh m, Fields f, Tree tree, cudaStream_t stream) {
    finish<true><<<1,clockThreads,0,stream>>>(m,f,tree,0);
}

void tree::enqueue(Mesh m, Fields f, Tree tree, cudaStream_t stream) {
    // A small update block distributes even short, uneven arteries across
    // SMs. A face warp computes 31 new traces plus one overlapping halo.
    constexpr int faceThreads = 128, updateThreads = 32;
    const int blocks = 1+(m.size-1)/updateThreads;
    const int nodes = 1+(tree.forks+7)/8+(tree.outlets+31)/32;
    const int interior = 1+(m.size-1)/(faceThreads/32*31);
    for (int i=0; i<capacity; ++i) {
        interfaces<<<interior+nodes,faceThreads,0,stream>>>(m,f,tree,nodes);
        update<true><<<blocks,updateThreads,0,stream>>>(m,f,0.,tree.batch);
        finish<false><<<1,clockThreads,0,stream>>>(m,f,tree,i);
    }
}
} // namespace eon::cardio1d::gpu
