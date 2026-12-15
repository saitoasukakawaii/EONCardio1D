#pragma once
#include "MonolithicBE.hpp"
#include <algorithm>
#include <cmath>

namespace eon::cardio1d {
// Both vectors follow MonolithicBE::previous() in physical units.
// Relative tolerances are dimensionless and may be zero.
struct MonolithicTolerances {
    Vector absolute,relative;

    void validate(std::size_t n)const{
        if(absolute.size()!=n||relative.size()!=n)
            throw std::invalid_argument("monolithic time tolerance dimension mismatch");
        for(std::size_t k=0;k<n;++k)
            if(!std::isfinite(absolute[k])||!std::isfinite(relative[k])||absolute[k]<=0.||relative[k]<0.)
                throw std::invalid_argument("invalid monolithic time tolerance");
    }
};
struct MonolithicAdaptiveResult {
    MonolithicStepResult accepted;
    double errorRatio;
    std::size_t limitingComponent,errorRejections;
};
struct MonolithicAccuracyError : std::runtime_error { using std::runtime_error::runtime_error; };

// Publish the full step only. Two independent BE half steps approximate
// half its leading local error on smooth trajectories.
inline MonolithicAdaptiveResult advanceAdaptiveMonolithicBE(CoupledNetwork& network,
    MonolithicState& state,double requestedDt,const MonolithicZeroD& zero,
    const std::vector<StoragePortBinding>& bindings,const Vector& cellScale,const Vector& xScale,
    const MonolithicStepControl& control,const MonolithicTolerances& tolerance,
    const KrylovOptions& options={},MonolithicPreconditioner pc=MonolithicPreconditioner::cellJacobi){
    double h=initialMonolithicDt(network,requestedDt,control);
    tolerance.validate(network.cellResidualLayout().size()+state.x.size());
    std::size_t rejected=0;
    for(std::size_t retries=0;;++retries){
        const double mid=state.time+.5*h,end=state.time+h;
        if(!(state.time<mid&&mid<end&&std::isfinite(end)))
            throw std::invalid_argument("unrepresentable monolithic half step");
        MonolithicBE full(network,state,h,zero,bindings,cellScale);
        const auto start=full.previous();
        AnalyticNewtonResult coarse,fine;
        try{
            coarse=full.solve(start,xScale,1e-10,options,pc);
            auto scratch=network.cloneCommitted();
            auto z=state;
            MonolithicBE first(*scratch,z,mid-state.time,zero,bindings,cellScale);
            auto half=first.solve(start,xScale,1e-10,options,pc);
            first.accept(*scratch,z,half.nonlinear.x);
            MonolithicBE second(*scratch,z,end-mid,zero,bindings,cellScale);
            fine=second.solve(second.previous(),xScale,1e-10,options,pc);
            second.accept(*scratch,z,fine.nonlinear.x);
            if(z.time!=end)throw std::runtime_error("monolithic endpoints differ");
        }catch(const KrylovConvergenceError&){
            if(retries==control.maxRetries||h<=control.minDt)throw;
            h=std::max(control.minDt,.5*h);
            continue;
        }
        double ratio=0.;
        std::size_t limiting=0;
        for(std::size_t k=0;k<start.size();++k){
            const double x=coarse.nonlinear.x[k];
            const double scale=tolerance.absolute[k]+tolerance.relative[k]*
                std::max(std::abs(start[k]),std::abs(x));
            const double error=2.*std::abs(x-fine.nonlinear.x[k])/scale;
            if(!std::isfinite(scale)||!std::isfinite(error))
                throw std::runtime_error("nonfinite monolithic time error");
            if(error>ratio){ratio=error;limiting=k;}
        }
        const double factor=ratio==0.?2.:std::clamp(.9/std::sqrt(ratio),.2,2.);
        const double next=std::clamp(h*factor,control.minDt,control.maxDt);
        if(ratio>1.){
            if(retries==control.maxRetries||next>=h)
                throw MonolithicAccuracyError("monolithic time error above tolerance");
            ++rejected;
            h=next;
            continue;
        }
        return {{full.accept(network,state,coarse.nonlinear.x),h,retries?std::min(h,next):next,
            retries,coarse.nonlinear.iterations,coarse.linearIterations},ratio,limiting,rejected};
    }
}
} // namespace eon::cardio1d
