#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eon::cardio1d {
using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;
inline void finiteVector(const Vector& x, std::size_t n) {
    if (x.size()!=n || !std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);}))
        throw std::runtime_error("invalid multiport response");
}
// Evaluate all columns from the same committed state. The evaluator must
// implement a repeatable trial, including its own rollback between calls.
// Perturbations and returned derivatives are in caller-specified SI units.
template<class Evaluate>
Matrix responseJacobian(const Vector& x, const Vector& scale, Evaluate evaluate,
                        double relativeStep=1e-5) {
    const auto n=x.size(); finiteVector(x,n); finiteVector(scale,n);
    if (!n || !std::isfinite(relativeStep) || relativeStep<=0)
        throw std::invalid_argument("invalid Jacobian controls");
    const auto base=evaluate(x); finiteVector(base,base.size());
    if (base.empty()) throw std::invalid_argument("empty response");
    Matrix J(base.size(),Vector(n));
    for (std::size_t j=0;j<n;++j) {
        if (scale[j]<=0) throw std::invalid_argument("nonpositive perturbation scale");
        const double h=relativeStep*std::max(std::abs(x[j]),scale[j]);
        auto a=x,b=x; a[j]+=h; b[j]-=h;
        const double width=a[j]-b[j];
        if (!std::isfinite(width) || width<=0) throw std::runtime_error("unrepresentable perturbation");
        const auto fa=evaluate(a),fb=evaluate(b);
        finiteVector(fa,base.size()); finiteVector(fb,base.size());
        for (std::size_t i=0;i<base.size();++i) J[i][j]=(fa[i]-fb[i])/width;
    }
    for (const auto& row:J) finiteVector(row,n);
    return J;
}
// Scaled partial-pivot dense solve; matrix and rhs are intentionally copied.
inline Vector solveDense(Matrix A, Vector b) {
    const auto n=b.size(); finiteVector(b,n);
    if (!n || A.size()!=n) throw std::invalid_argument("invalid dense system");
    Vector s(n);
    for (std::size_t i=0;i<n;++i) {
        finiteVector(A[i],n);
        for(double v:A[i]) s[i]=std::max(s[i],std::abs(v));
        if (!s[i]) throw std::runtime_error("singular Jacobian row");
    }
    for (std::size_t k=0;k<n;++k) {
        auto p=k;
        for (std::size_t i=k+1;i<n;++i)
            if (std::abs(A[i][k])/s[i]>std::abs(A[p][k])/s[p]) p=i;
        if (std::abs(A[p][k])<=64*std::numeric_limits<double>::epsilon()*s[p])
            throw std::runtime_error("singular or ill-conditioned Jacobian");
        std::swap(A[p],A[k]); std::swap(b[p],b[k]); std::swap(s[p],s[k]);
        for (std::size_t i=k+1;i<n;++i) {
            const double m=A[i][k]/A[k][k];
            for (std::size_t j=k+1;j<n;++j) A[i][j]-=m*A[k][j];
            b[i]-=m*b[k];
        }
    }
    Vector x(n);
    for(std::size_t i=n;i-->0;) {
        double v=b[i]; for(std::size_t j=i+1;j<n;++j) v-=A[i][j]*x[j];
        x[i]=v/A[i][i];
    }
    finiteVector(x,n); return x;
}
struct NewtonResult { Vector x; double residual; std::size_t iterations; };
// No solver commits inside this routine. Re-evaluate the returned x and
// commit both domains only after all caller-side acceptance checks pass.
template<class Evaluate>
NewtonResult interfaceNewton(Vector x, const Vector& xScale, const Vector& rScale,
                             Evaluate evaluate, double tolerance=1e-8,
                             std::size_t maxIterations=20) {
    const auto n=x.size(); finiteVector(x,n); finiteVector(xScale,n); finiteVector(rScale,n);
    if (!n || !std::isfinite(tolerance) || tolerance<=0 || !maxIterations)
        throw std::invalid_argument("invalid Newton controls");
    for (std::size_t j=0;j<n;++j) if(xScale[j]<=0 || rScale[j]<=0)
        throw std::invalid_argument("nonpositive Newton scale");
    auto norm=[&](const Vector& r){finiteVector(r,n); double m=0;
        for(std::size_t j=0;j<n;++j) m=std::max(m,std::abs(r[j]/rScale[j]));
        return m;};
    auto r=evaluate(x); double err=norm(r);
    for(std::size_t it=0;it<=maxIterations;++it) {
        if(err<=tolerance) return {x,err,it};
        if(it==maxIterations) break;
        auto J=responseJacobian(x,xScale,evaluate);
        Vector b(n);
        for(std::size_t i=0;i<n;++i) {
            b[i]=-r[i]/rScale[i];
            for(std::size_t j=0;j<n;++j) J[i][j]*=xScale[j]/rScale[i];
        }
        const auto dx=solveDense(J,b); bool accepted=false;
        for(int ls=0;ls<24;++ls) {
            auto y=x; for(std::size_t j=0;j<n;++j) y[j]+=std::ldexp(dx[j]*xScale[j],-ls);
            Vector ry; double ey;
            try { ry=evaluate(y); ey=norm(ry); }
            catch(const std::runtime_error&) { continue; }
            if(ey<err) { x=std::move(y); r=std::move(ry); err=ey; accepted=true; break; }
        }
        if(!accepted) throw std::runtime_error("interface Newton line search failed");
    }
    throw std::runtime_error("interface Newton iteration limit");
}
} // namespace eon::cardio1d
