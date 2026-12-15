#pragma once
#include "Multiport.hpp"

namespace eon::cardio1d {
struct KrylovConvergenceError : std::runtime_error { using std::runtime_error::runtime_error; };
struct KrylovOptions {
    std::size_t restart=24, maxLinearIterations=120, maxNewtonIterations=20;
    double relativeLinearTolerance=1e-3, relativeDifference=1e-5;
};
struct KrylovLinearResult {Vector x;std::size_t iterations;double residual;};
struct NewtonKrylovResult {NewtonResult nonlinear;std::size_t evaluations,linearIterations;};
namespace krylov_detail {
inline double dot(const Vector& a,const Vector& b){long double s=0;for(std::size_t i=0;i<a.size();++i)s+=static_cast<long double>(a[i])*b[i];return static_cast<double>(s);}
inline double norm2(const Vector& a){double s=0.;for(double v:a)s=std::hypot(s,v);return s;}
inline double normInf(const Vector& a){double s=0.;for(double v:a)s=std::max(s,std::abs(v));return s;}
inline void axpy(Vector& y,double a,const Vector& x){for(std::size_t i=0;i<y.size();++i)y[i]+=a*x[i];}
}
// Restarted GMRES with twice-modified Gram-Schmidt. Only O(n*restart)
// vector storage; no dense n-by-n matrix. Recompute the true operator
// residual at each restart/estimated convergence before accepting.
template<class Operator>
KrylovLinearResult restartedGMRES(const Vector& b,Operator apply,const KrylovOptions& opt={}) {
    using namespace krylov_detail;
    const auto n=b.size();finiteVector(b,n);
    if(!n||!opt.restart||!opt.maxLinearIterations||!std::isfinite(opt.relativeLinearTolerance)||
       opt.relativeLinearTolerance<=0||opt.relativeLinearTolerance>=1)throw std::invalid_argument("invalid GMRES controls");
    const double bn=norm2(b);Vector x(n,0.),r=b;
    if(!std::isfinite(bn))throw std::runtime_error("nonfinite GMRES rhs norm");
    if(bn==0)return {x,0,0.};
    const double tol=opt.relativeLinearTolerance*bn;
    std::size_t iterations=0;
    while(iterations<opt.maxLinearIterations){
        const double beta=norm2(r);
        if(beta<=tol)return {x,iterations,beta/bn};
        const auto m=std::min({opt.restart,opt.maxLinearIterations-iterations,n});
        std::vector<Vector> V;V.reserve(m+1);V.push_back(r);for(double& z:V[0])z/=beta;
        Matrix H(m+1,Vector(m,0.));Vector cs(m),sn(m),g(m+1,0.);g[0]=beta;
        std::size_t used=0;
        for(std::size_t j=0;j<m;++j){
            auto w=apply(V[j]);finiteVector(w,n);const double initial=norm2(w);
            for(int pass=0;pass<2;++pass)for(std::size_t i=0;i<=j;++i){const double h=dot(V[i],w);H[i][j]+=h;axpy(w,-h,V[i]);}
            H[j+1][j]=norm2(w);
            const bool breakdown=H[j+1][j]<=64*std::numeric_limits<double>::epsilon()*initial;
            if(!breakdown){for(double& z:w)z/=H[j+1][j];V.push_back(std::move(w));}
            for(std::size_t i=0;i<j;++i){const double a=H[i][j],c=H[i+1][j];H[i][j]=cs[i]*a+sn[i]*c;H[i+1][j]=-sn[i]*a+cs[i]*c;}
            const double pivot=std::hypot(H[j][j],H[j+1][j]);
            if(!std::isfinite(pivot)||pivot<=std::numeric_limits<double>::min())throw std::runtime_error("singular GMRES projected system");
            cs[j]=H[j][j]/pivot;sn[j]=H[j+1][j]/pivot;H[j][j]=pivot;H[j+1][j]=0.;
            g[j+1]=-sn[j]*g[j];g[j]*=cs[j];++iterations;used=j+1;
            if(breakdown||std::abs(g[j+1])<=tol)break;
        }
        Vector y(used);
        for(std::size_t i=used;i-->0;){double d=g[i];for(std::size_t j=i+1;j<used;++j)d-=H[i][j]*y[j];y[i]=d/H[i][i];}
        finiteVector(y,used);for(std::size_t j=0;j<used;++j)axpy(x,y[j],V[j]);finiteVector(x,n);
        auto ax=apply(x);finiteVector(ax,n);r=b;axpy(r,-1.,ax);
        if(norm2(r)<=tol)return {x,iterations,norm2(r)/bn};
    }
    throw KrylovConvergenceError("GMRES iteration limit or inconsistent directional operator");
}

// Matrix-free scaled interface Newton. The caller may provide a cheap inverse
// diagonal of the S_r^-1 J S_x operator (e.g. frozen characteristic impedance).
// It is a right preconditioner only, NOT a full analytic network Jacobian.
// evaluate() must start every trial from the same committed state.
template<class Evaluate,class InverseDiagonal>
NewtonKrylovResult interfaceNewtonKrylov(Vector x,const Vector& xScale,const Vector& rScale,
    Evaluate evaluate,InverseDiagonal inverseDiagonal,double tolerance=1e-8,const KrylovOptions& opt={}) {
    using namespace krylov_detail;
    const auto n=x.size();finiteVector(x,n);finiteVector(xScale,n);finiteVector(rScale,n);
    if(!n||!std::isfinite(tolerance)||tolerance<=0||!opt.maxNewtonIterations||!std::isfinite(opt.relativeDifference)||opt.relativeDifference<=0)
        throw std::invalid_argument("invalid Newton-Krylov controls");
    for(std::size_t i=0;i<n;++i)if(xScale[i]<=0||rScale[i]<=0)throw std::invalid_argument("invalid Newton-Krylov scaling");
    std::size_t evaluations=0,linearIterations=0;
    auto eval=[&](const Vector& z){++evaluations;auto r=evaluate(z);if(r.size()!=n)throw std::logic_error("Newton-Krylov response dimension changed");finiteVector(r,n);for(std::size_t i=0;i<n;++i)r[i]/=rScale[i];finiteVector(r,n);return r;};
    auto r=eval(x);
    for(std::size_t k=0;k<=opt.maxNewtonIterations;++k){
        const double err=normInf(r);if(err<=tolerance)return {{x,err,k},evaluations,linearIterations};
        if(k==opt.maxNewtonIterations)break;
        // Refresh the base trial, since previous differencing and line searches
        // may have overwritten pending adapter states. Freeze M for this solve.
        r=eval(x);const auto minv=inverseDiagonal(x);finiteVector(minv,n);
        for(double z:minv)if(z==0.)throw std::runtime_error("zero inverse diagonal");
        Vector xs(n);for(std::size_t i=0;i<n;++i)xs[i]=x[i]/xScale[i];finiteVector(xs,n);
        auto Jv=[&](const Vector& v){
            Vector d(n);for(std::size_t i=0;i<n;++i)d[i]=v[i]*minv[i];finiteVector(d,n);
            const double dn=normInf(d);if(dn==0.)return Vector(n,0.);
            double h=opt.relativeDifference*std::max(1.,normInf(xs))/dn;
            for(int reduce=0;reduce<=8;++reduce,h*=.5){
                Vector a=x,b=x;bool distinctA=false,distinctB=false;
                for(std::size_t i=0;i<n;++i){const double dz=h*d[i]*xScale[i];a[i]+=dz;b[i]-=dz;distinctA|=a[i]!=x[i];distinctB|=b[i]!=x[i];}
                if(!std::isfinite(h)||h<=0||!distinctA||!distinctB)break;
                std::optional<Vector> pa,pb;
                try{pa=eval(a);}catch(const std::runtime_error&){}
                try{pb=eval(b);}catch(const std::runtime_error&){}
                if(pa&&pb){Vector z(n);for(std::size_t i=0;i<n;++i)z[i]=((*pa)[i]-(*pb)[i])/(2*h);finiteVector(z,n);return z;}
                if(reduce==8&&(pa||pb)){Vector z(n);for(std::size_t i=0;i<n;++i)z[i]=pa?((*pa)[i]-r[i])/h:(r[i]-(*pb)[i])/h;finiteVector(z,n);return z;}
            }
            throw std::runtime_error("no feasible matrix-free directional perturbation");
        };
        Vector b=r;for(double& v:b)v=-v;
        const auto linear=restartedGMRES(b,Jv,opt);linearIterations+=linear.iterations;
        Vector dx(n);for(std::size_t i=0;i<n;++i)dx[i]=linear.x[i]*minv[i]*xScale[i];finiteVector(dx,n);
        bool accepted=false;
        for(int ls=0;ls<24;++ls){
            Vector y=x;axpy(y,std::ldexp(1.,-ls),dx);Vector ry;
            try{ry=eval(y);}catch(const std::runtime_error&){continue;}
            if(normInf(ry)<err){x=std::move(y);r=std::move(ry);accepted=true;break;}
        }
        if(!accepted)throw std::runtime_error("Newton-Krylov line search failed");
    }
    throw std::runtime_error("Newton-Krylov iteration limit");
}
} // namespace eon::cardio1d
