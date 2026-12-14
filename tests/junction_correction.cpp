#include "eoncardio1d/JunctionCorrection.hpp"
#include <iomanip>
#include <iostream>
#include <memory>
using namespace eon::cardio1d;
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
template<class F>void reject(F f){bool caught=false;try{f();}catch(const std::exception&){caught=true;}require(caught,"invalid correction accepted");}
Vec product(const Mat& a,const Vec& x){
    Vec y(a.size());for(std::size_t i=0;i<a.size();++i){long double sum=0.;
        for(std::size_t j=0;j<x.size();++j)sum+=static_cast<long double>(a[i][j])*x[j];
        y[i]=static_cast<double>(sum);
    }return y;
}
double error(const Vec& x,const Vec& y){
    require(x.size()==y.size(),"vector shape");double e=0.;
    for(std::size_t j=0;j<x.size();++j)e=std::max(e,std::abs(x[j]-y[j])/std::max({1e-10,std::abs(x[j]),std::abs(y[j])}));
    return e;
}
int main()try{
    std::size_t cases=0;double worst=0.,residual=0.;
    for(std::size_t n:{4u,8u,23u,65u,128u})for(std::size_t k:{std::size_t{0},std::size_t{1},std::min(n,std::size_t{7}),n})
        for(int seed=0;seed<3;++seed){
        Mat t(n,Vec(n,0.));Vec scale(n);
        for(std::size_t j=0;j<n;++j){
            scale[j]=std::pow(10.,-3.+6.*j/(n-1.));
            t[j][j]=scale[j]*(3.+.1*seed);
            if(j)t[j][j-1]=-.23*scale[j];
            if(j+1<n)t[j][j+1]=.17*scale[j];
        }
        auto full=t;std::vector<SchurEntry> e;
        for(std::size_t j=0;j<k;++j){
            const auto row=(j+seed)%n,col=(row+2)%n;
            const double v=scale[row]*(.25+.05*std::sin(j+seed));
            e.push_back({row,col,v});full[row][col]+=v;
            e.push_back({row,(row+3)%n,-.13*scale[row]});full[row][(row+3)%n]-=.13*scale[row];
        }
        std::reverse(e.begin(),e.end());auto calls=std::make_shared<std::size_t>(0);
        FrozenJunctionCorrection p(n,[factor=CachedDenseLU(t),calls](const Vec& r){++*calls;return factor.solve(r);},e);
        require(p.correctionRows()==k&&*calls==k,"endpoint rank or setup count");
        for(int q=0;q<3;++q){
            Vec x(n);for(std::size_t j=0;j<n;++j)x[j]=.7+.4*std::sin(.37*j+q);
            const auto r=product(full,x),y=p.apply(r);
            worst=std::max(worst,error(x,y));residual=std::max(residual,error(r,product(full,y)));
            require(y==p.apply(r),"factor replay changed");++cases;
        }
        require(*calls==k+(k?12u:6u),"apply inverse count");
    }
    const auto identity=[](const Vec& r){return r;};
    reject([&]{FrozenJunctionCorrection p(0,identity,{});});
    reject([&]{FrozenJunctionCorrection p(2,{},{});});
    reject([&]{FrozenJunctionCorrection p(2,identity,{},0);});
    reject([&]{FrozenJunctionCorrection p(2,identity,{{2,0,1.}});});
    reject([&]{FrozenJunctionCorrection p(2,identity,{{0,2,1.}});});
    reject([&]{FrozenJunctionCorrection p(2,identity,{{0,0,std::numeric_limits<double>::infinity()}});});
    reject([&]{FrozenJunctionCorrection p(2,identity,{{0,1,0.},{0,1,1.}});});
    reject([&]{FrozenJunctionCorrection p(2,identity,{{0,1,1.},{1,0,1.}},1);});
    reject([&]{FrozenJunctionCorrection p(1,identity,{{0,0,-1.}});});
    reject([&]{FrozenJunctionCorrection p(2,[](const Vec&){return Vec{};},{{0,1,1.}});});
    const FrozenJunctionCorrection p(2,identity,{{0,1,0.}});
    reject([&]{p.apply(Vec{1.});});
    reject([&]{p.apply(Vec{1.,std::numeric_limits<double>::quiet_NaN()});});
    require(p.correctionRows()==0&&p.apply(Vec{1.,2.})==Vec{1.,2.},"zero correction path");
    require(cases==180&&worst<1e-10&&residual<1e-10,"junction correction coverage or accuracy");
    std::cout<<std::setprecision(12)<<"junction correction cases="<<cases<<" invalid=12 max_solution_error="<<worst
        <<" max_residual_error="<<residual<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
