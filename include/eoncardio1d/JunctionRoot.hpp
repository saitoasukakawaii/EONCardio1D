#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d::junction {

// The legacy junction systems are square, with 2, 3, or 4 vessels.
// First half: velocity (or flow for stenosis); second half: positive area.
// Fixed capacity, per-call stack storage, no dependency or shared workspace.
inline constexpr std::size_t capacity=8;
class SmallVector {
    std::size_t n_;
    std::array<double,capacity> data_{};
public:
    explicit SmallVector(std::size_t n):n_(n) {
        if(n!=4&&n!=6&&n!=8)throw std::invalid_argument("unsupported junction size");
    }
    std::size_t size() const noexcept {return n_;}
    double& operator()(std::size_t i) noexcept {return data_[i];}
    double operator()(std::size_t i) const noexcept {return data_[i];}
    bool finite() const noexcept {
        for(std::size_t i=0;i<n_;++i)if(!std::isfinite(data_[i]))return false;
        return true;
    }
    bool admissible() const noexcept {
        if(!finite())return false;
        for(std::size_t i=n_/2;i<n_;++i)if(data_[i]<=0.)return false;
        return true;
    }
};
class SmallMatrix {
    std::size_t n_;
    std::array<double,capacity*capacity> data_{};
public:
    explicit SmallMatrix(std::size_t n):n_(n) {
        if(n!=4&&n!=6&&n!=8)throw std::invalid_argument("unsupported junction matrix size");
    }
    std::size_t size() const noexcept {return n_;}
    double& operator()(std::size_t i,std::size_t j) noexcept {return data_[i*capacity+j];}
    double operator()(std::size_t i,std::size_t j) const noexcept {return data_[i*capacity+j];}
    void setZero() noexcept {data_.fill(0.);}
    bool finite() const noexcept {
        for(std::size_t i=0;i<n_;++i)for(std::size_t j=0;j<n_;++j)
            if(!std::isfinite((*this)(i,j)))return false;
        return true;
    }
};
namespace detail {
inline double norm(const SmallVector& v) {
    double n=0.;
    for(std::size_t i=0;i<v.size();++i)n=std::hypot(n,v(i));
    return n;
}
inline double scaledMax(const SmallVector& f,const SmallVector& row) {
    double v=0.;
    for(std::size_t i=0;i<f.size();++i) {
        const double a=std::abs(f(i)/row(i));
        if(!std::isfinite(a))return std::numeric_limits<double>::infinity();
        v=std::max(v,a);
    }
    return v;
}
inline SmallVector scaledResidual(const SmallVector& f,const SmallVector& row) {
    SmallVector v(f.size());
    for(std::size_t i=0;i<f.size();++i)v(i)=f(i)/row(i);
    return v;
}
// Row-scaled partial-pivot elimination on an already nondimensionalized
// Jacobian. All arithmetic and permutations are local to the call.
inline bool linear(SmallMatrix A,SmallVector b,SmallVector& x) {
    const auto n=b.size();
    SmallVector scale(n);
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<n;++j)scale(i)=std::max(scale(i),std::abs(A(i,j)));
        if(!std::isfinite(scale(i))||scale(i)==0.)return false;
    }
    for(std::size_t k=0;k<n;++k) {
        std::size_t pivot=k;
        for(std::size_t i=k+1;i<n;++i)
            if(std::abs(A(i,k))/scale(i)>std::abs(A(pivot,k))/scale(pivot))pivot=i;
        if(!std::isfinite(A(pivot,k))||
           std::abs(A(pivot,k))<=64.*std::numeric_limits<double>::epsilon()*scale(pivot))
            return false;
        if(pivot!=k) {
            for(std::size_t j=0;j<n;++j)std::swap(A(pivot,j),A(k,j));
            std::swap(b(pivot),b(k));std::swap(scale(pivot),scale(k));
        }
        for(std::size_t i=k+1;i<n;++i) {
            const double m=A(i,k)/A(k,k);
            for(std::size_t j=k+1;j<n;++j)A(i,j)-=m*A(k,j);
            b(i)-=m*b(k);
        }
    }
    for(std::size_t i=n;i-->0;) {
        double v=b(i);
        for(std::size_t j=i+1;j<n;++j)v-=A(i,j)*x(j);
        x(i)=v/A(i,i);
    }
    return x.finite();
}
} // namespace detail

// Status 1: scaled residual qualified; 0: invalid initial controls/state;
// 2: residual-evaluation budget exhausted; 4: no admissible descent.
// A failed solve never publishes an iterate to the caller. The physical
// residual equations and analytic Jacobian belong to the existing node code.
// Characteristic row derivatives determine velocity/flow scales; area scales
// are the initial local areas. Residual row scales remain fixed in the solve.
template<class Equations>
int solve(Equations& eq,SmallVector& u,int maxEvaluations=1000,double maxStep=20.,
          double tolerance=1e-13) {
    using namespace detail;
    const auto n=u.size(),m=n/2;
    if(maxEvaluations<=0||!std::isfinite(maxStep)||maxStep<=0.||
       !std::isfinite(tolerance)||tolerance<=0.||!u.admissible())return 0;
    SmallVector x=u,f(n),col(n),row(n);
    SmallMatrix J(n);
    int evaluations=1;
    if(eq(x,f)!=0||!f.finite())return 0;
    if(eq.df(x,J)!=0||!J.finite())return 0;
    for(std::size_t i=0;i<m;++i) {
        col(i+m)=x(i+m);
        const double d=std::abs(J(i,i));
        if(!std::isfinite(d)||d==0.)return 4;
        col(i)=std::max({std::abs(x(i)),1./d,
                         std::abs(J(i,i+m)/d)*col(i+m)});
        if(!std::isfinite(col(i))||col(i)<=0.)return 4;
    }
    for(std::size_t i=0;i<n;++i) {
        row(i)=std::abs(f(i));
        for(std::size_t j=0;j<n;++j)
            row(i)=std::max(row(i),std::abs(J(i,j)*col(j)));
        if(!std::isfinite(row(i))||row(i)<=0.)return 4;
    }
    for(;;) {
        if(scaledMax(f,row)<=tolerance){u=x;return 1;}
        if(evaluations>=maxEvaluations)return 2;
        J.setZero();
        if(eq.df(x,J)!=0||!J.finite())return 4;
        SmallMatrix A(n);SmallVector rhs(n),dx(n),grad(n);
        const auto residual=scaledResidual(f,row);
        const double merit=norm(residual);
        if(!std::isfinite(merit))return 4;
        for(std::size_t i=0;i<n;++i) {
            rhs(i)=-residual(i);
            for(std::size_t j=0;j<n;++j) {
                A(i,j)=(J(i,j)*col(j))/row(i);
                if(!std::isfinite(A(i,j)))return 4;
                grad(j)-=A(i,j)*residual(i);
            }
        }
        auto descend=[&](SmallVector direction) {
            const double length=norm(direction);
            if(!std::isfinite(length)||length<=0.)return false;
            const double cap=std::min(1.,maxStep/length);
            for(int ls=0;ls<40&&evaluations<maxEvaluations;++ls) {
                SmallVector y=x,fy(n);
                const double alpha=std::ldexp(cap,-ls);
                bool changed=false;
                for(std::size_t j=0;j<n;++j){
                    y(j)+=alpha*direction(j)*col(j);
                    changed=changed||(y(j)!=x(j));
                }
                if(!changed||!y.admissible())continue;
                ++evaluations;
                try {
                    if(eq(y,fy)!=0||!fy.finite())continue;
                }catch(const std::runtime_error&){continue;}
                const double next=norm(scaledResidual(fy,row));
                if(std::isfinite(next)&&(next<merit||scaledMax(fy,row)<=tolerance)) {
                    x=y;f=fy;return true;
                }
            }
            return false;
        };
        if(linear(A,rhs,dx)&&descend(dx))continue;
        // Descent fallback when the Newton direction is singular or cannot
        // find a positive-area residual-reducing trial. Normalize the
        // gradient in scaled coordinates before backtracking.
        const double g=norm(grad);
        if(std::isfinite(g)&&g>0.) {
            for(std::size_t j=0;j<n;++j)grad(j)/=g;
            if(descend(grad))continue;
        }
        return evaluations>=maxEvaluations?2:4;
    }
}
} // namespace eon::cardio1d::junction
