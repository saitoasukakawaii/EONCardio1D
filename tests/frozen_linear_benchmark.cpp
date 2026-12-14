#include "eoncardio1d/FrozenLinearBenchmark.hpp"
#include "eoncardio1d/CoupledSchur.hpp"
#include <iomanip>
#include <iostream>
#include <limits>
using namespace eon::cardio1d;
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
void require(bool x,const char* s){if(!x)throw std::runtime_error(s);}
template<class F>void reject(F f){bool bad=false;try{f();}catch(const std::exception&){bad=true;}require(bad,"invalid benchmark accepted");}
Vec product(const Mat& a,const Vec& x){Vec y(a.size());for(std::size_t i=0;i<a.size();++i){long double s=0.;for(std::size_t j=0;j<x.size();++j)s+=static_cast<long double>(a[i][j])*x[j];y[i]=static_cast<double>(s);}return y;}
struct Result {Vec x;std::size_t iterations;double reportedResidual;};
// Independent dense reference for the scaled, right-preconditioned operator.
const auto solve=[](const Vec& b,auto apply){
    Mat a(b.size(),Vec(b.size()));Vec e(b.size());
    for(std::size_t j=0;j<b.size();++j){e[j]=1.;const auto c=apply(e);e[j]=0.;for(std::size_t i=0;i<b.size();++i)a[i][j]=c[i];}
    return Result{CachedDenseLU(a).solve(b),b.size(),0.};
};
int main()try{
    std::size_t cases=0;double worst=0.,residual=0.;
    for(std::size_t n:{1u,2u,7u,19u})for(int seed=0;seed<5;++seed)for(int mode=0;mode<3;++mode){
        Mat a(n,Vec(n));Vec xs(n),rs(n),exact(n),diagonal(n);
        for(std::size_t j=0;j<n;++j){xs[j]=std::pow(10.,-3.+6.*j/std::max(1.,double(n-1)));rs[j]=std::pow(10.,2.-4.*j/std::max(1.,double(n-1)));exact[j]=xs[j]*(.6+.2*std::sin(j+seed));}
        for(std::size_t i=0;i<n;++i){for(std::size_t j=0;j<n;++j)a[i][j]=rs[i]/xs[j]*(i==j?3.:.09*std::sin(i+2*j+seed)/n);diagonal[i]=a[i][i];}
        std::size_t builds=0,inv=0,jvp=0;
        auto freeze=[&]{++builds;return [&,lu=CachedDenseLU(a)](Vec r){++inv;if(mode==2)return lu.solve(r);for(std::size_t i=0;i<n;++i)r[i]*=mode==1?1./diagonal[i]:xs[i]/rs[i];return r;};};
        auto op=[&](const Vec& d){++jvp;return product(a,d);};
        const auto q=benchmarkFrozenLinear(product(a,exact),exact,xs,rs,freeze,op,solve,1e-11,1e-11);
        require(builds==1&&q.iterations==n&&q.inverseCalls==n+1&&q.jvpCalls==n&&inv==n+1&&jvp==n+1,"timing scope or call accounting");
        require(q.setupMs>=0.&&q.solveMs>=0.&&q.inverseMs>=0.&&q.jvpMs>=0.,"negative timing");
        worst=std::max(worst,q.relativeSolutionError);residual=std::max(residual,q.relativeResidual);++cases;
    }
    const Vec b{1.,2.},scale{1.,1.};const auto identity=[](const Vec& r){return r;};const auto freeze=[&]{return identity;};
    const auto badSolve=[](const Vec& r,auto){return Result{Vec(r.size(),0.),1,0.};};
    const auto wrongSize=[](const Vec&,auto){return Result{Vec{},1,0.};};
    reject([&]{benchmarkFrozenLinear(b,b,scale,scale,freeze,identity,badSolve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,scale,scale,freeze,identity,wrongSize,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,Vec{1.,0.},scale,freeze,identity,solve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,scale,Vec{1.,-1.},freeze,identity,solve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,scale,scale,freeze,identity,solve,0.,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,scale,scale,freeze,identity,solve,1e-9,std::numeric_limits<double>::infinity());});
    reject([&]{benchmarkFrozenLinear(Vec{0.,0.},b,scale,scale,freeze,identity,solve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,Vec{0.,0.},scale,scale,freeze,identity,solve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,Vec{1.,3.},scale,scale,freeze,identity,solve,1e-9,1e-9);});
    reject([&]{benchmarkFrozenLinear(b,b,scale,scale,freeze,[](const Vec&){return Vec{1.,std::numeric_limits<double>::quiet_NaN()};},solve,1e-9,1e-9);});
    require(cases==60,"benchmark case count");
    std::cout<<std::setprecision(12)<<"benchmark accounting cases="<<cases<<" rejected=10 max_solution_error="<<worst<<" max_residual_error="<<residual<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
