#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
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
    // A physically inadmissible perturbation may reject a trial (e.g. a
    // sonic port). Shrink the central stencil, then use a feasible one-sided
    // secant if no central stencil exists. Shape/config errors still escape.
    auto probe=[&](const Vector& y)->std::optional<Vector> {
        std::optional<Vector> value;
        try { value=evaluate(y); }
        catch(const std::runtime_error&) { return std::nullopt; }
        finiteVector(*value,base.size());
        return value;
    };
    for (std::size_t j=0;j<n;++j) {
        if (scale[j]<=0) throw std::invalid_argument("nonpositive perturbation scale");
        double h=relativeStep*std::max(std::abs(x[j]),scale[j]);
        std::optional<Vector> oneSided;
        bool central=false;
        for(int reduce=0;reduce<=8;++reduce,h*=0.5) {
            auto a=x,b=x; a[j]+=h; b[j]-=h;
            const double plus=a[j]-x[j], minus=x[j]-b[j];
            if(!std::isfinite(plus) || !std::isfinite(minus) || plus<=0 || minus<=0) break;
            const auto fa=probe(a), fb=probe(b);
            if(fa && fb) {
                for(std::size_t i=0;i<base.size();++i) J[i][j]=((*fa)[i]-(*fb)[i])/(plus+minus);
                central=true; break;
            }
            if(fa || fb) {
                Vector column(base.size());
                for(std::size_t i=0;i<base.size();++i)
                    column[i]=fa?((*fa)[i]-base[i])/plus:(base[i]-(*fb)[i])/minus;
                finiteVector(column,base.size());
                // Keep the first feasible stencil to avoid gratuitous roundoff
                // amplification when the base is exactly on a domain boundary.
                if(!oneSided) oneSided=std::move(column);
            }
        }
        if(!central) {
            if(!oneSided) throw std::runtime_error("no feasible Jacobian perturbation");
            for(std::size_t i=0;i<base.size();++i) J[i][j]=(*oneSided)[i];
        }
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
struct InterfaceSolveStats {
    std::size_t evaluations=0, jacobians=0, backtracks=0;
    bool reused=false, fallbackNewton=false;
};

namespace interface_detail {
// Good Broyden update of the scaled Jacobian, using the *actual* damped
// displacement and two responses to the SAME window (Broyden, 1965).
// Drop unresolvable secants. A bad approximation is cheaper to rebuild
// than to propagate through subsequent windows.
inline bool updateSecant(Matrix& J,const Vector& x,const Vector& y,
                         const Vector& r,const Vector& next,
                         const Vector& xScale,const Vector& rScale) {
    const auto n=x.size();
    Vector s(n);
    double norm2=0., size=1.;
    for(std::size_t j=0;j<n;++j) {
        s[j]=(y[j]-x[j])/xScale[j];
        norm2+=s[j]*s[j];
        size=std::max(size,std::abs(x[j]/xScale[j]));
    }
    if(!std::isfinite(norm2) || std::sqrt(norm2)<=32*std::numeric_limits<double>::epsilon()*size)
        return false;
    for(std::size_t i=0;i<n;++i) {
        double error=(next[i]-r[i])/rScale[i];
        for(std::size_t j=0;j<n;++j) error-=J[i][j]*s[j];
        for(std::size_t j=0;j<n;++j) {
            J[i][j]+=error*(s[j]/norm2);
            if(!std::isfinite(J[i][j])) return false;
        }
    }
    return true;
}

// Both methods use the same SI perturbations, scaling, partial pivoting,
// admissibility checks, tolerance and strict decrease in the infinity norm.
template<class Evaluate>
NewtonResult solve(Vector x, const Vector& xScale, const Vector& rScale,
                   Evaluate& evaluate, double tolerance, std::size_t maxIterations,
                   Matrix* approximation, InterfaceSolveStats& stats) {
    const auto n=x.size(); finiteVector(x,n); finiteVector(xScale,n); finiteVector(rScale,n);
    if (!n || !std::isfinite(tolerance) || tolerance<=0 || !maxIterations)
        throw std::invalid_argument("invalid Newton controls");
    for (std::size_t j=0;j<n;++j) if(xScale[j]<=0 || rScale[j]<=0)
        throw std::invalid_argument("nonpositive Newton scale");
    auto norm=[&](const Vector& r){finiteVector(r,n); double m=0;
        for(std::size_t j=0;j<n;++j) m=std::max(m,std::abs(r[j]/rScale[j]));
        if(!std::isfinite(m)) throw std::runtime_error("nonfinite scaled interface residual");
        return m;};
    auto trial=[&](const Vector& p) {
        ++stats.evaluations;
        auto value=evaluate(p);
        if(value.size()!=n) throw std::logic_error("changed interface response dimension");
        return value;
    };
    auto r=trial(x); double err=norm(r);
    Matrix J;
    if(approximation && !approximation->empty()) {
        if(approximation->size()!=n) throw std::invalid_argument("invalid secant matrix size");
        for(const auto& row:*approximation) finiteVector(row,n);
        J=*approximation;
        stats.reused=err>tolerance;
    }
    std::size_t it=0;
    while(err>tolerance) {
        if(it==maxIterations) throw std::runtime_error("interface Newton iteration limit");
        const bool fresh=J.empty();
        if(fresh) {
            ++stats.jacobians;
            J=responseJacobian(x,xScale,trial);
            for(std::size_t i=0;i<n;++i)
                for(std::size_t j=0;j<n;++j) J[i][j]*=xScale[j]/rScale[i];
        }
        Vector b(n),dx;
        for(std::size_t i=0;i<n;++i) b[i]=-r[i]/rScale[i];
        try {dx=solveDense(J,b);}
        catch(const std::runtime_error&) {
            if(fresh) throw;
            J.clear();continue;
        }
        bool accepted=false;
        for(int ls=0;ls<24;++ls) {
            auto y=x; for(std::size_t j=0;j<n;++j) y[j]+=std::ldexp(dx[j]*xScale[j],-ls);
            Vector ry; double ey;
            try { finiteVector(y,n); ry=trial(y); ey=norm(ry); }
            catch(const std::runtime_error&) {++stats.backtracks;continue;}
            if(ey<err) {
                if(!approximation || !updateSecant(J,x,y,r,ry,xScale,rScale)) J.clear();
                x=std::move(y); r=std::move(ry); err=ey; accepted=true; ++it; break;
            }
            ++stats.backtracks;
        }
        if(!accepted) {
            if(fresh) throw std::runtime_error("interface Newton line search failed");
            J.clear(); // retry at the same iterate with a local finite difference
        }
    }
    if(approximation) *approximation=std::move(J);
    return {std::move(x),err,it};
}
} // namespace interface_detail

// No solver commits inside these routines. Re-evaluate the returned x and
// commit both domains only after all caller-side acceptance checks pass.
template<class Evaluate>
NewtonResult interfaceNewton(Vector x, const Vector& xScale, const Vector& rScale,
                             Evaluate evaluate, double tolerance=1e-8,
                             std::size_t maxIterations=20, InterfaceSolveStats* report=nullptr) {
    InterfaceSolveStats stats;
    auto result=interface_detail::solve(std::move(x),xScale,rScale,evaluate,tolerance,
                                        maxIterations,nullptr,stats);
    if(report) *report=stats;
    return result;
}

// Caller owns the scaled approximation. An empty matrix requests a cold
// start. Never reuse residuals across windows. On failure neither the given
// matrix nor the previous statistics are overwritten.
template<class Evaluate>
NewtonResult interfaceBroyden(Vector x, const Vector& xScale, const Vector& rScale,
                              Evaluate evaluate, Matrix& approximation, double tolerance=1e-8,
                              std::size_t maxIterations=20, InterfaceSolveStats* report=nullptr) {
    InterfaceSolveStats stats;
    auto result=interface_detail::solve(std::move(x),xScale,rScale,evaluate,tolerance,
                                        maxIterations,&approximation,stats);
    if(report) *report=stats;
    return result;
}
} // namespace eon::cardio1d
