#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eon::cardio1d {
struct FrozenLinearReceipt {
    std::size_t iterations=0, inverseCalls=0, jvpCalls=0;
    double setupMs=0., solveMs=0., inverseMs=0., jvpMs=0.;
    double relativeResidual=0., relativeSolutionError=0.;
};
namespace frozen_bench_detail {
using Vec=std::vector<double>;
using Clock=std::chrono::steady_clock;
inline double elapsed(Clock::time_point start){
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}
inline void check(const Vec& x,std::size_t n){
    if(x.size()!=n||!std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);}))
        throw std::invalid_argument("invalid benchmark vector");
}
inline double norm(const Vec& x){double n=0.;for(double v:x)n=std::hypot(n,v);return n;}
inline Vec divide(Vec x,const Vec& s){
    for(std::size_t j=0;j<x.size();++j)x[j]/=s[j];
    check(x,s.size());return x;
}
inline Vec difference(Vec x,const Vec& y){
    for(std::size_t j=0;j<x.size();++j)x[j]-=y[j];
    check(x,y.size());return x;
}
}
// A frozen, manufactured physical system J*d = rhs. Freeze must return a
// fixed linear inverse M^-1. Solve receives scaled rhs and operator
// R^-1*J*M^-1*R, returns {x, iterations, ...}. The final physical recovery
// is included in inverse and solve times/counts. The independent final JVP
// audit and known-solution comparison are excluded from all timings.
// The caller owns any warmup and must supply the SAME rhs/scales/reference
// for all PCs being compared. No acceptance decision uses wall-clock time.
template<class Freeze,class Jvp,class Solve>
FrozenLinearReceipt benchmarkFrozenLinear(const std::vector<double>& rhs,
    const std::vector<double>& reference,const std::vector<double>& xScale,
    const std::vector<double>& rScale,Freeze freeze,Jvp jvp,Solve solve,
    double residualTolerance,double solutionTolerance){
    using namespace frozen_bench_detail;
    const auto n=rhs.size();check(rhs,n);check(reference,n);check(xScale,n);check(rScale,n);
    if(!n||!std::isfinite(residualTolerance)||residualTolerance<=0.||residualTolerance>=1.||
       !std::isfinite(solutionTolerance)||solutionTolerance<=0.||solutionTolerance>=1.)
        throw std::invalid_argument("invalid benchmark tolerances");
    for(std::size_t j=0;j<n;++j)if(xScale[j]<=0.||rScale[j]<=0.)throw std::invalid_argument("nonpositive benchmark scale");
    const auto b=divide(rhs,rScale),xr=divide(reference,xScale);
    const double bn=norm(b),xn=norm(xr);
    if(!std::isfinite(bn)||bn<=0.||!std::isfinite(xn)||xn<=0.)throw std::invalid_argument("zero or invalid benchmark norm");
    FrozenLinearReceipt out;
    auto start=Clock::now();const auto inverse=freeze();out.setupMs=elapsed(start);
    const auto physical=[&](const Vec& z){
        check(z,n);Vec r(n);for(std::size_t j=0;j<n;++j)r[j]=z[j]*rScale[j];check(r,n);
        const auto t=Clock::now();auto d=inverse(r);out.inverseMs+=elapsed(t);++out.inverseCalls;
        check(d,n);return d;
    };
    const auto apply=[&](const Vec& z){
        const auto d=physical(z);const auto t=Clock::now();auto y=jvp(d);
        out.jvpMs+=elapsed(t);++out.jvpCalls;check(y,n);return divide(std::move(y),rScale);
    };
    start=Clock::now();const auto linear=solve(b,apply);check(linear.x,n);
    const auto d=physical(linear.x);out.solveMs=elapsed(start);out.iterations=linear.iterations;
    // Do not trust the solver's projected/recurrence residual alone.
    const auto ax=jvp(d);check(ax,n);
    out.relativeResidual=norm(divide(difference(ax,rhs),rScale))/bn;
    out.relativeSolutionError=norm(divide(difference(d,reference),xScale))/xn;
    if(!std::isfinite(out.relativeResidual)||out.relativeResidual>residualTolerance||
       !std::isfinite(out.relativeSolutionError)||out.relativeSolutionError>solutionTolerance)
        throw std::runtime_error("frozen benchmark independent residual or manufactured solution gate failed");
    return out;
}
} // namespace eon::cardio1d
