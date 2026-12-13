#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d {
// All vessels synchronize at the macro-window boundaries. Choose dyadic
// subdivisions from committed CFL limits (including Ccfl); recheck each
// actual local interval and face before advancing. No clocks persist here.
struct LocalTimePlan {
    std::size_t ticks=1;
    std::vector<std::size_t> updates;
    std::size_t stride(std::size_t v) const {return ticks/updates.at(v);}
};
inline LocalTimePlan planLocalTime(double dt,std::span<const double> limits,
                                  double fraction=.5,std::size_t maxTicks=1024) {
    if(!std::isfinite(dt)||dt<=0||limits.empty()||!std::isfinite(fraction)||
       fraction<=0||fraction>1||!maxTicks||maxTicks>1048576)
        throw std::invalid_argument("invalid local time controls");
    LocalTimePlan plan;
    for(double limit:limits) {
        if(!std::isfinite(limit)||limit<=0)throw std::invalid_argument("invalid vessel CFL limit");
        std::size_t n=1;
        while(dt/static_cast<double>(n)>fraction*limit) {
            if(n>maxTicks/2)throw std::runtime_error("local time tick budget exceeded");
            n*=2;
        }
        plan.updates.push_back(n);plan.ticks=std::max(plan.ticks,n);
    }
    return plan;
}
// Integrate actual axial numerical fluxes on each vessel's two faces. The
// register stores A and Q equation fluxes separately; averaging face states
// before evaluating a nonlinear momentum flux would not be equivalent.
struct BoundaryFluxAverage {double leftA,rightA,leftQ,rightQ;};
class BoundaryFluxRegister {
    long double duration=0,la=0,ra=0,lq=0,rq=0;
public:
    void add(double h,BoundaryFluxAverage f) {
        if(!std::isfinite(h)||h<=0||!std::isfinite(f.leftA)||!std::isfinite(f.rightA)||
           !std::isfinite(f.leftQ)||!std::isfinite(f.rightQ))
            throw std::runtime_error("invalid boundary flux contribution");
        duration+=h;la+=static_cast<long double>(h)*f.leftA;ra+=static_cast<long double>(h)*f.rightA;
        lq+=static_cast<long double>(h)*f.leftQ;rq+=static_cast<long double>(h)*f.rightQ;
    }
    BoundaryFluxAverage finish(double h) {
        if(!std::isfinite(h)||h<=0||std::abs(duration-h)>1e-12L*h)
            throw std::runtime_error("incomplete local flux window");
        const BoundaryFluxAverage f{double(la/h),double(ra/h),double(lq/h),double(rq/h)};
        if(!std::isfinite(f.leftA)||!std::isfinite(f.rightA)||!std::isfinite(f.leftQ)||!std::isfinite(f.rightQ))
            throw std::runtime_error("nonfinite averaged flux");
        *this={};return f;
    }
};
} // namespace eon::cardio1d
