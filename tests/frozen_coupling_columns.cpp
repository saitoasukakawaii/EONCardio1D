#include "eoncardio1d/DirectionalBaseCache.hpp"
#include "eoncardio1d/PressureCouplingColumns.hpp"
#include <iomanip>
#include <iostream>
#include <limits>
using namespace eon::cardio1d;
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void rejects(F f){bool ok=false;try{f();}catch(const std::exception&){ok=true;}require(ok,"bad input accepted");}
void cacheAudit(){
    struct Command {int node,control;double value,impedance;};
    DirectionalBaseCache<Command,Vec> cache;
    Vec x{1.,0.,3.};std::vector<Command> cmd{{1,0,4.,0.},{2,1,5.,6.}};
    auto build=[&](std::span<const double> s,std::span<const Command> c){
        cache.invalidate();return Vec{s[0],c[0].value,c[1].impedance};};
    require(cache.get(x,cmd,build)==Vec{1.,4.,6.},"initial base");
    for(int j=0;j<64;++j)require(cache.get(x,cmd,build)==Vec{1.,4.,6.},"cached base");
    require(cache.stats().builds==1&&cache.stats().hits==64,"cache reuse");
    x[1]=-0.;cache.get(x,cmd,build);require(cache.stats().builds==2,"signed zero key");
    x[0]=std::nextafter(1.,2.);cache.get(x,cmd,build);require(cache.stats().builds==3,"one ULP key");
    cmd[0].value=7.;require(cache.get(x,cmd,build)[1]==7.,"command value key");
    cmd[1].impedance=8.;require(cache.get(x,cmd,build)[2]==8.,"impedance key");
    cmd[0].control=2;cache.get(x,cmd,build);cmd[0].node=3;cache.get(x,cmd,build);
    std::swap(cmd[0],cmd[1]);cache.get(x,cmd,build);require(cache.stats().builds==8,"command identity/order key");
    cache.invalidate();cache.get(x,cmd,build);require(cache.stats().builds==9,"scratch invalidation");
    auto bad=x;bad[0]=10.;rejects([&]{cache.get(bad,cmd,[&](auto,auto)->Vec{throw std::runtime_error("failed base");});});
    require(cache.stats().builds==9,"failed base published");
    cache.get(x,cmd,build);require(cache.stats().builds==10,"failed base recovery");
    cache.get(x,cmd,build);require(cache.stats().hits==65,"recovered hit");
}
Vec product(const Mat& a,const Vec& x){Vec y(a.size());for(std::size_t i=0;i<a.size();++i){long double s=0.;for(std::size_t j=0;j<x.size();++j)s+=static_cast<long double>(a[i][j])*x[j];y[i]=static_cast<double>(s);}return y;}
double error(double a,double b){return std::abs(a-b)/std::max({1e-12,std::abs(a),std::abs(b)});}
int main()try{
    cacheAudit();std::size_t cases=0;double worst=0.;
    for(std::size_t n:{2u,6u,20u})for(std::size_t count:{1u,2u,5u})for(bool shared:{false,true})for(double dt:{1e-5,.01,.5}){
        const std::size_t m=2*count;constexpr double ps=133.322387415,fs=1e6;
        Mat d(m,Vec(m));for(std::size_t i=0;i<m;++i)d[i][i]=2.+.1*i;
        std::vector<PressurePortLinearization> ports;std::vector<PressureBindingIndices> bindings;
        for(std::size_t j=0;j<count;++j){const double sign=j%2?-1.:1.;const std::size_t a=2*(j%(n/2));
            ports.push_back({a,a+1,sign*1e-8*(j+1),sign*2e-7,-2e-10*(j+1),{{a,.04*(j+1)},{a+1,sign*.2}}});
            bindings.push_back({shared?0:2*j,shared?1:2*j+1});}
        const auto blocks=assemblePressureCoupling(n,m,dt,ps,fs,ports,bindings,d);
        for(int k=0;k<4;++k){Vec u(n),z(m);for(std::size_t j=0;j<n;++j)u[j]=1e-5*std::sin(.7*j+k+.2);
            for(std::size_t j=0;j<m;++j)z[j]=std::cos(.5*j+k+.3);
            Vec upper(n),lower=product(d,z);const auto bu=blocks.b.apply(z),cu=blocks.c.apply(u),dz=product(blocks.d,z);
            for(std::size_t j=0;j<count;++j){const auto p=ports[j];const auto b=bindings[j];const double pressure=ps*z[b.pressure];
                upper[p.areaRow]-=dt*p.dRhsArea*pressure;upper[p.flowRow]-=dt*p.dRhsFlow*pressure;
                double out=p.dOutflow*pressure;for(auto q:p.cells)out+=q.dOutflow*u[q.column];lower[b.volume]-=fs*out;}
            for(std::size_t j=0;j<n;++j)worst=std::max(worst,error(upper[j],bu[j]));
            for(std::size_t j=0;j<m;++j)worst=std::max(worst,error(lower[j],cu[j]+dz[j]));
            ++cases;
        }
    }
    const Mat d{{1.,0.},{0.,1.}};const std::vector<PressurePortLinearization> p{{0,1,1.,2.,3.,{{0,4.}}}};
    const std::vector<PressureBindingIndices> b{{0,1}};
    rejects([&]{assemblePressureCoupling(2,2,0.,1.,1.,p,b,d);});
    rejects([&]{assemblePressureCoupling(2,2,1.,1.,1.,p,{},d);});
    rejects([&]{auto bad=p;bad[0].flowRow=0;assemblePressureCoupling(2,2,1.,1.,1.,bad,b,d);});
    rejects([&]{auto bad=p;bad[0].cells[0].column=2;assemblePressureCoupling(2,2,1.,1.,1.,bad,b,d);});
    rejects([&]{auto bad=b;bad[0].volume=2;assemblePressureCoupling(2,2,1.,1.,1.,p,bad,d);});
    rejects([&]{auto bad=p;bad[0].dOutflow=std::numeric_limits<double>::infinity();assemblePressureCoupling(2,2,1.,1.,1.,bad,b,d);});
    require(cases==216&&worst<1e-10,"coupling columns accuracy/coverage");
    std::cout<<std::setprecision(12)<<"cache builds=10 hits=65 failure recovery PASS; pressure columns cases="<<cases<<" invalid=6 max_error="<<worst<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
