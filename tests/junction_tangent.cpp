#include "eoncardio1d/JunctionTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
using Six=std::array<double,6>;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int cases=0,invalid=0;double valueError=0.,directionError=0.,linearityError=0.;};
void near(double a,double b,double scale,double tol,double& worst,const char* why){
    const double e=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(e)||e>tol){std::cerr<<std::setprecision(17)<<why<<" actual="<<a<<" expected="<<b<<" scaled_error="<<e<<'\n';throw std::runtime_error(why);}
    worst=std::max(worst,e);
}
// Independent primal formulas evaluated through the exact native Port.hpp.
double speed(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::speed(a,m.a0,m.beta,m.rho):std::sqrt(m.beta*std::sqrt(a/m.a0)/(2*m.rho));}
double invariant(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::invariant(a,m.a0,m.beta,m.rho):4*(speed(a,m)-speed(m.a0,m));}
double pressure(double a,FaceMaterial m,double offset){return offset+(m.kind==WallKind::vein?vein::pressure(a,m.a0,m.beta):m.beta*(std::sqrt(a/m.a0)-1));}
double inverse(double p,FaceMaterial m,double offset){return m.a0*(m.kind==WallKind::vein?vein::ratioFromPressure((p-offset)/m.beta):std::pow(1+(p-offset)/m.beta,2));}
double phi(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::phi(a,m.a0,m.beta,m.rho):m.beta*std::pow(a,1.5)/(3*m.rho*std::sqrt(m.a0));}
PortSample solveFace(const JunctionDirectionInput& f,double q,double t){
    const auto m=f.material;const auto x=f.interior;
    return solvePort(f.end,Control::outflow,q,x.area+t*x.dArea,x.flow+t*x.dFlow,m.rho,
        [&](double a){return invariant(a,m);},[&](double a){return speed(a,m);},
        [&](double a){return pressure(a,m,f.wallOffset);},[&](double p){return inverse(p,m,f.wallOffset);});
}
JunctionDirectionInput fixture(End end,FaceMaterial m,double a,double q,double head,double resistance){
    const double u=q/a,c=speed(a,m),ai=1.02*a,ui=u+invariant(a,m)-invariant(ai,m);
    const double offset=m.rho*(head-.5*u*u)+resistance*q-pressure(a,m,0.);
    JunctionDirectionInput f{end,{ai,axialSign(end)*ai*ui,.07*ai,.09*ai*speed(ai,m)},m,offset,resistance,{}};
    f.sample=solveFace(f,q,0.);
    return f;
}
double head(const JunctionDirectionInput& f,const PortSample& p){
    return (p.pressure-f.resistance*p.outflow)/f.material.rho+.5*std::pow(p.outflow/p.area,2);
}
std::array<PortSample,4> root(std::span<const JunctionDirectionInput> f,double t){
    std::array<double,4> q{},h{},ad{};
    std::array<PortSample,4> result{};
    for(std::size_t j=0;j<f.size();++j)q[j]=f[j].sample.outflow;
    for(int it=0;it<30;++it){
        long double sum=0.,weights=0.,mass=0.;
        for(std::size_t j=0;j<f.size();++j){
            result[j]=solveFace(f[j],q[j],t);h[j]=head(f[j],result[j]);
            ad[j]=1./(result[j].waveSpeed/result[j].area+f[j].resistance/f[j].material.rho);
            sum+=static_cast<long double>(ad[j])*h[j];weights+=ad[j];mass+=q[j];
        }
        const auto [lo,hi]=std::minmax_element(h.begin(),h.begin()+f.size());
        if(*hi-*lo<2e-11&&std::abs(mass)<1e-19L)return result;
        const double common=static_cast<double>((sum+mass)/weights);
        for(std::size_t j=0;j<f.size();++j)q[j]+=ad[j]*(h[j]-common);
    }
    throw std::runtime_error("reference junction root did not converge");
}
void junctionCases(Stats& stats){
    for(std::size_t n:{2u,3u,4u})for(bool mixed:{false,true})for(bool resistance:{false,true})for(int sign:{-1,0,1}){
        std::array<JunctionDirectionInput,4> f{};
        double cap=std::numeric_limits<double>::infinity();
        for(std::size_t j=0;j<n;++j){
            const FaceMaterial m{2e-5*(1.+.19*j),mixed&&j%2?40.:6e4*(1.+.07*j),1060.,mixed&&j%2?WallKind::vein:WallKind::artery};
            f[j].material=m;
            const double a=m.a0*(.91+.18*j/(n-1.));
            cap=std::min(cap,a*speed(a,m));
        }
        for(std::size_t j=0;j<n;++j){
            const auto m=f[j].material;const double a=m.a0*(.91+.18*j/(n-1.));
            const double q=sign*.15*cap*(j==0?1.:-1./(n-1.));
            const double r=resistance?(.15+1.05*j/(n-1.))*m.rho*speed(a,m)/a:0.;
            f[j]=fixture(j==0?End::outlet:End::inlet,m,a,q,.5,r);
        }
        for(std::size_t k=0;k<=2*n;++k){
            auto g=f;
            for(std::size_t j=0;j<n;++j){
                if(k!=j&&k!=2*n)g[j].interior.dArea=0.;
                if(k!=n+j&&k!=2*n)g[j].interior.dFlow=0.;
            }
            const auto span=std::span<const JunctionDirectionInput>(g.data(),n);
            const auto result=linearizeJunctionSample(span);
            constexpr double h=1e-3;
            const auto hi=root(span,h),lo=root(span,-h),hp=root(span,h/2),lp=root(span,-h/2);
            double mass=0.;
            for(std::size_t j=0;j<n;++j){
                const auto& m=f[j].material;const auto p=f[j].sample;const auto d=result.faces[j];
                const auto fd=[&](double x,double y,double a,double b){return (4*(a-b)/h-(x-y)/(2*h))/3.;};
                near(d.face.dArea,fd(hi[j].area,lo[j].area,hp[j].area,lp[j].area),p.area,3e-6,stats.directionError,"junction area");
                near(d.dOutflow,fd(hi[j].outflow,lo[j].outflow,hp[j].outflow,lp[j].outflow),p.area*p.waveSpeed,3e-6,stats.directionError,"junction flow");
                mass+=d.dOutflow;
                const double u=p.outflow/p.area;
                const double dh=(d.dPressure-f[j].resistance*d.dOutflow)/m.rho+
                    u*(d.dOutflow-u*d.face.dArea)/p.area;
                near(dh,result.dHead,p.waveSpeed*p.waveSpeed,1e-12,stats.linearityError,"junction head differential");
            }
            near(mass,0.,cap,1e-12,stats.linearityError,"junction mass derivative");
            ++stats.cases;
        }
    }
}
void stenosisCases(Stats& stats){
    for(int sign:{-1,0,1})for(double inertia:{0.,1e5,1e6}){
        const FaceMaterial a{3e-5,6e4,1060.},b{2e-5,7e4,1060.};
        const double q=sign*2e-6,dt=.001,prev=.8*q;
        const StenosisLaw law{1e8,2e12,inertia};
        const double drop=law.linear*q+law.quadratic*q*std::abs(q)+inertia*(q-prev)/dt;
        auto up=fixture(End::outlet,a,a.a0*1.03,q,3.+drop/a.rho,0.);
        auto down=fixture(End::inlet,b,b.a0*.97,-q,3.,0.);
        for(double dp:{0.,1e-7}){
            const auto native=[&](double t){return solveStenosisCharacteristic(law,a.rho,prev+t*dp,dt,
                [&](double qq){return solveFace(up,qq,t);},[&](double qq){return solveFace(down,qq,t);});};
            const auto center=native(0.);
            const auto d=linearizeStenosisSample(law,center,up,down,dp);
            constexpr double h=1e-3;const auto hi=native(h),lo=native(-h),hp=native(h/2),lp=native(-h/2);
            const double fd=(4*(hp.flow-lp.flow)/h-(hi.flow-lo.flow)/(2*h))/3.;
            near(d.dFlow,fd,a.a0*speed(a.a0,a),3e-6,stats.directionError,"stenosis history direction");
            near(d.upstream.dOutflow+d.downstream.dOutflow,0.,a.a0*speed(a.a0,a),1e-12,stats.linearityError,"stenosis mass");
            ++stats.cases;
        }
    }
}
}
int main()try{
    Stats s;junctionCases(s);
    stenosisCases(s);check(s.cases==270,"junction and stenosis coverage");
    std::cout<<std::setprecision(12)<<"junction/stenosis cases="<<s.cases<<" max_scaled_direction_error="<<s.directionError
        <<" max_scaled_constraint_error="<<s.linearityError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
