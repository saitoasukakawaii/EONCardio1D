#include "eoncardio1d/CoupledSchur.hpp"
#include <iomanip>
#include <iostream>
#include <memory>
using namespace eon::cardio1d;
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
Vec product(const Mat& a,const Vec& x){
    Vec y(a.size());for(std::size_t i=0;i<a.size();++i){long double sum=0.;
        for(std::size_t j=0;j<x.size();++j)sum+=static_cast<long double>(a[i][j])*x[j];
        y[i]=static_cast<double>(sum);
    }return y;
}
double error(const Vec& a,const Vec& b){
    require(a.size()==b.size(),"vector size");double e=0.;
    for(std::size_t i=0;i<a.size();++i)e=std::max(e,std::abs(a[i]-b[i])/std::max({1e-10,std::abs(a[i]),std::abs(b[i])}));
    return e;
}
template<class F>void reject(F f){bool caught=false;try{f();}catch(const std::exception&){caught=true;}require(caught,"invalid input accepted");}
int main()try{
    double luError=0.,schurError=0.,residualError=0.;std::size_t luCases=0,schurCases=0;
    for(std::size_t n:{1u,2u,3u,8u,21u,48u})for(int seed=0;seed<5;++seed){
        Mat a(n,Vec(n));for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j)
            a[i][j]=i==j?3.:.09*std::sin(.37*(i+1)*(j+2)+seed)/n;
        for(std::size_t i=0;i<n;++i)std::swap(a[i],a[(i+seed+1)%n]);
        for(std::size_t i=0;i<n;++i){const double s=std::pow(10.,-12.+24.*i/std::max(1.,double(n-1)));
            for(double& v:a[i])v*=s;
        }
        const CachedDenseLU factor(a);
        for(int k=0;k<6;++k){Vec x(n);for(std::size_t i=0;i<n;++i)x[i]=.6+.4*std::cos(.41*i+k);
            const auto b=product(a,x),y=factor.solve(b);luError=std::max(luError,error(x,y));
            require(y==factor.solve(b),"LU factor replay changed");++luCases;
        }
    }
    for(std::size_t n:{1u,2u,5u,17u,40u})for(std::size_t m:{1u,3u,9u})for(int mode=0;mode<4;++mode){
        Mat a(n,Vec(n)),d(m,Vec(m)),full(n+m,Vec(n+m));std::vector<SchurEntry> b,c;
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<n;++j){a[i][j]=i==j?4.:.1*std::sin(i+2*j+.2)/n;full[i][j]=a[i][j];}
        for(std::size_t i=0;i<m;++i)for(std::size_t j=0;j<m;++j){d[i][j]=i==j?3.:.12*std::cos(2*i+j+.3)/m;full[n+i][n+j]=d[i][j];}
        if(mode&1)for(std::size_t j=0;j<m;++j){const auto i=(j*7+1)%n;const double v=.3+.02*j;b.push_back({i,j,v});full[i][n+j]=v;}
        if(mode&2)for(std::size_t i=0;i<m;++i){const auto j=(i*3+2)%n;const double v=-.2-.01*i;c.push_back({i,j,v});full[n+i][j]=v;}
        auto calls=std::make_shared<std::size_t>(0);
        FrozenCoupledSchur pc([a=CachedDenseLU(a),calls](const Vec& r){++*calls;return a.solve(r);},
            SparseCouplingBlock(n,m,b),SparseCouplingBlock(m,n,c),d);
        const auto setup=*calls;require(setup==(mode&1?m:0u),"Schur active columns");
        for(int k=0;k<5;++k){Vec x(n+m);for(std::size_t j=0;j<x.size();++j)x[j]=.7+.5*std::sin(.23*j+k);
            const auto r=product(full,x),y=pc.apply(r);schurError=std::max(schurError,error(x,y));
            residualError=std::max(residualError,error(r,product(full,y)));
            require(y==pc.apply(r),"Schur factor replay changed");++schurCases;
        }
        require(*calls==setup+20,"Schur apply must use two frozen vessel inverses");
    }
    reject([]{CachedDenseLU x(Mat{});});reject([]{CachedDenseLU x(Mat{{1.,2.},{2.,4.}});});
    reject([]{CachedDenseLU x(Mat{{1.,2.},{3.}});});reject([]{CachedDenseLU x(Mat{{0.}});});
    reject([]{CachedDenseLU x(Mat{{std::numeric_limits<double>::infinity()}});});
    reject([]{const CachedDenseLU x(Mat{{1.}});x.solve(Vec{});});
    reject([]{SparseCouplingBlock x(1,1,{{1,0,1.}});});
    reject([]{SparseCouplingBlock x(1,1,{{0,0,1.},{0,0,2.}});});
    reject([]{SparseCouplingBlock x(1,1,{{0,0,std::numeric_limits<double>::quiet_NaN()}});});
    reject([]{FrozenCoupledSchur x([](const Vec& r){return r;},SparseCouplingBlock(1,1,{{0,0,1.}}),SparseCouplingBlock(1,1,{{0,0,1.}}),Mat{{1.}});});
    reject([]{FrozenCoupledSchur x({},SparseCouplingBlock(1,1,{}),SparseCouplingBlock(1,1,{}),Mat{{1.}});});
    reject([]{FrozenCoupledSchur x([](const Vec& r){return r;},SparseCouplingBlock(2,1,{}),SparseCouplingBlock(1,1,{}),Mat{{1.}});});
    require(luCases==180&&schurCases==300&&luError<1e-10&&schurError<1e-10&&residualError<1e-10,"Schur accuracy or coverage");
    std::cout<<std::setprecision(12)<<"LU cases="<<luCases<<" Schur cases="<<schurCases<<" invalid=12 max_LU_error="<<luError
        <<" max_Schur_error="<<schurError<<" max_Schur_residual_error="<<residualError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
