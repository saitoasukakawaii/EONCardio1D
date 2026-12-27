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
    bool usedIncrements=false;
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
    auto mode=ZeroDCoordinates::absolute;
    std::size_t retries=0;
    for(;;){
        // Round both clock readings before forming the two subintervals.
        // Fast-math may otherwise reassociate end-mid to h/2 and move
        // the fine solution one ULP away from the accepted endpoint.
        const volatile double mid=state.time+.5*h,end=state.time+h;
        if(!(state.time<mid&&mid<end&&std::isfinite(end)))
            throw std::invalid_argument("unrepresentable monolithic half step");
        MonolithicBE full(network,state,h,zero,bindings,cellScale,mode);
        const auto start=full.previous();
        AnalyticNewtonResult coarse,fine;
        try{
            coarse=full.solve(start,xScale,1e-10,options,pc);
            auto scratch=network.cloneCommitted();
            auto z=state;
            MonolithicBE first(*scratch,z,mid-state.time,zero,bindings,cellScale,mode);
            auto half=first.solve(start,xScale,1e-10,options,pc);
            first.accept(*scratch,z,half.nonlinear.x);
            MonolithicBE second(*scratch,z,end-mid,zero,bindings,cellScale,mode);
            fine=second.solve(second.previous(),xScale,1e-10,options,pc);
            second.accept(*scratch,z,fine.nonlinear.x);
            if(mode==ZeroDCoordinates::differentialIncrements)
                fine.nonlinear.x=second.physicalState(std::move(fine.nonlinear.x));
            if(z.time!=end)throw std::runtime_error("monolithic endpoints differ");
        }catch(const NewtonRoundoffStall& stall){
            // Retry once at the SAME h, without spending a step reduction.
            const auto n=cellScale.size();
            if(mode!=ZeroDCoordinates::absolute||stall.component<n||
               stall.component-n>=zero.differential.size()||!zero.differential[stall.component-n])throw;
            mode=ZeroDCoordinates::differentialIncrements;
            continue;
        }catch(const KrylovConvergenceError&){
            if(retries==control.maxRetries||h<=control.minDt)throw;
            ++retries;
            h=std::max(control.minDt,.5*h);
            continue;
        }
        const bool shifted=mode==ZeroDCoordinates::differentialIncrements;
        const auto initial=shifted?full.physicalState(start):Vector{};
        const auto endpoint=shifted?full.physicalState(coarse.nonlinear.x):Vector{};
        double ratio=0.;
        std::size_t limiting=0;
        for(std::size_t k=0;k<start.size();++k){
            const double x=shifted?endpoint[k]:coarse.nonlinear.x[k];
            const double scale=tolerance.absolute[k]+tolerance.relative[k]*
                std::max(std::abs(shifted?initial[k]:start[k]),std::abs(x));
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
            ++retries;
            ++rejected;
            h=next;
            continue;
        }
        return {{full.accept(network,state,coarse.nonlinear.x),h,retries?std::min(h,next):next,
            retries,coarse.nonlinear.iterations,coarse.linearIterations},ratio,limiting,rejected,shifted};
    }
}

struct MonolithicRunResult {
    double nextDt,peakErrorRatio=0.;
    std::size_t steps=0,stopsReached=0,accuracyRetries=0,iterationRetries=0;
};

// Stream diagnostics after each joint commit. The last argument marks a
// prescribed endpoint. Observers may read the committed domains for output.
using MonolithicObserver=std::function<void(const MonolithicAdaptiveResult&,bool)>;

inline MonolithicRunResult integrateAdaptiveMonolithicBE(CoupledNetwork& network,
    MonolithicState& state,double initialDt,const Vector& stops,std::size_t maxSteps,
    const MonolithicZeroD& zero,const std::vector<StoragePortBinding>& bindings,
    const Vector& cellScale,const Vector& xScale,const MonolithicStepControl& control,
    const MonolithicTolerances& tolerance,const KrylovOptions& options={},
    MonolithicPreconditioner pc=MonolithicPreconditioner::cellJacobi,
    const MonolithicObserver& observe={}){
    MonolithicRunResult run{initialMonolithicDt(network,initialDt,control)};
    if(!maxSteps||stops.empty()||state.time!=network.time())
        throw std::invalid_argument("invalid monolithic integration interval");
    double previous=state.time;
    for(double stop:stops){
        if(!std::isfinite(stop)||stop<=previous)
            throw std::invalid_argument("monolithic stops must be finite and strictly increasing");
        previous=stop;
    }
    while(run.stopsReached<stops.size()&&run.steps<maxSteps){
        const double target=stops[run.stopsReached];
        const double gap=target-state.time;
        double h=std::min(run.nextDt,gap);
        // Avoid creating a sub-minimum remainder when two regular
        // steps fit. The solver may still shorten either step on retry.
        if(h<gap&&gap-h<control.minDt&&.5*gap>=control.minDt)h=.5*gap;
        // Subtraction followed by addition need not recover the same double.
        // Split an inexact landing or a near-ULP tail before committing.
        const double end=state.time+h;
        if((h==gap&&end!=target)||end>target||
           (end<target&&std::nextafter(end,target)==target))
            h=std::min(h,.5*gap);
        auto bounds=control;
        // A short terminal remainder may cross the usual floor exactly once.
        // It must still satisfy the full accuracy and conservation gates.
        if(h==gap)bounds.minDt=std::min(control.minDt,gap);
        const auto result=advanceAdaptiveMonolithicBE(network,state,h,zero,bindings,
            cellScale,xScale,bounds,tolerance,options,pc);
        ++run.steps;
        run.nextDt=std::max(control.minDt,result.accepted.nextDt);
        run.peakErrorRatio=std::max(run.peakErrorRatio,result.errorRatio);
        run.accuracyRetries+=result.errorRejections;
        run.iterationRetries+=result.accepted.retries-result.errorRejections;
        const bool reached=state.time==target;
        if(reached)++run.stopsReached;
        if(observe)observe(result,reached);
    }
    return run;
}
} // namespace eon::cardio1d
