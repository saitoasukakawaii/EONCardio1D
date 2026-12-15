#pragma once
#include "NewtonKrylov.hpp"
#include <functional>

namespace eon::cardio1d {
// Physical residual -> physical state direction. Freeze once per Newton
// iteration; GMRES must see a linear, fixed preconditioner.
using PhysicalInverse=std::function<Vector(const Vector&)>;
struct NewtonRoundoffStall : std::runtime_error {
    std::size_t component;
    explicit NewtonRoundoffStall(std::size_t k):
        std::runtime_error("analytic Newton line search failed at floating-point resolution"),component(k){}
};
struct AnalyticNewtonResult {
    NewtonResult nonlinear;
    std::size_t residualEvaluations=0,jvpEvaluations=0,linearIterations=0;
};
template<class Residual,class Jvp,class Freeze,class Admissible>
AnalyticNewtonResult analyticNewtonKrylov(Vector x,const Vector& xScale,const Vector& rScale,
    Residual residual,Jvp jvp,Freeze freeze,Admissible admissible,
    double tolerance=1e-10,const KrylovOptions& options={}){
    const auto n=x.size();
    finiteVector(x,n);finiteVector(xScale,n);finiteVector(rScale,n);
    if(!n||!std::isfinite(tolerance)||tolerance<=0.||!options.maxNewtonIterations||
       !options.restart||!options.maxLinearIterations||
       !std::isfinite(options.relativeLinearTolerance)||options.relativeLinearTolerance<=0.||options.relativeLinearTolerance>=1.)
        throw std::invalid_argument("invalid analytic Newton controls");
    for(std::size_t k=0;k<n;++k)if(xScale[k]<=0.||rScale[k]<=0.)
        throw std::invalid_argument("nonpositive analytic Newton scale");
    if(!admissible(x))throw std::invalid_argument("inadmissible Newton initial state");
    AnalyticNewtonResult result;
    auto evaluate=[&](const Vector& y){
        ++result.residualEvaluations;auto r=residual(y);finiteVector(r,n);
        for(std::size_t k=0;k<n;++k)r[k]/=rScale[k];
        finiteVector(r,n);return r;
    };
    auto r=evaluate(x);
    for(std::size_t iteration=0;iteration<=options.maxNewtonIterations;++iteration){
        const double error=krylov_detail::normInf(r);
        if(error<=tolerance){
            result.nonlinear={std::move(x),error,iteration};return result;
        }
        if(iteration==options.maxNewtonIterations)break;
        const PhysicalInverse inverse=freeze(x);
        auto physical=[&](const Vector& y){
            finiteVector(y,n);Vector d(n);
            if(inverse){
                for(std::size_t k=0;k<n;++k)d[k]=y[k]*rScale[k];
                finiteVector(d,n);d=inverse(d);finiteVector(d,n);
            }else for(std::size_t k=0;k<n;++k)d[k]=y[k]*xScale[k];
            finiteVector(d,n);return d;
        };
        auto apply=[&](const Vector& y){
            auto d=physical(y);
            ++result.jvpEvaluations;
            auto out=jvp(x,d);finiteVector(out,n);
            for(std::size_t k=0;k<n;++k)out[k]/=rScale[k];
            finiteVector(out,n);return out;
        };
        Vector b=r;for(auto& v:b)v=-v;
        const auto linear=restartedGMRES(b,apply,options);
        result.linearIterations+=linear.iterations;
        const auto dx=physical(linear.x);
        bool accepted=false;
        for(int ls=0;ls<24;++ls){
            auto y=x;for(std::size_t k=0;k<n;++k)y[k]+=std::ldexp(dx[k],-ls);
            if(!admissible(y))continue;
            try{
                auto f=evaluate(y);
                if(krylov_detail::normInf(f)<error){
                    x=std::move(y);r=std::move(f);accepted=true;break;
                }
            }catch(const std::runtime_error&){ /* inadmissible physical trial */ }
        }
        if(!accepted){
            for(std::size_t k=0;k<n;++k)
                if(std::abs(r[k])==error&&dx[k]!=0.&&x[k]+dx[k]==x[k])
                    throw NewtonRoundoffStall(k);
            throw std::runtime_error("analytic Newton line search failed");
        }
    }
    throw KrylovConvergenceError("analytic Newton iteration limit");
}
} // namespace eon::cardio1d
