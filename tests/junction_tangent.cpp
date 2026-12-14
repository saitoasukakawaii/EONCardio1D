#include "eoncardio1d/JunctionTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
using Six=std::array<double,6>;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int cases=0,invalid=0,cancellationCases=0;double valueError=0.,directionError=0.,linearityError=0.,cancellationError=0.;};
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
PortSample solveFace(const JunctionDirectionInput& f,double q,double t){
    const auto m=f.material;const auto x=f.interior;
    return solvePort(f.end,Control::outflow,q,x.area+t*x.dArea,x.flow+t*x.dFlow,m.rho,
        [&](double a){return invariant(a,m);},[&](double a){return speed(a,m);},
        [&](double a){return pressure(a,m,f.wallOffset);},[&](double p){return inverse(p,m,f.wallOffset);});
}
JunctionDirectionInput fixture(End end,FaceMaterial m,double a,double q,double head,double resistance){
    const double u=q/a,ai=1.02*a,ui=u+invariant(a,m)-invariant(ai,m);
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
// Solve the n head equations D_j*dq_j+dH=b_j and the mass equation
// sum(dq_j)=0 as a full bordered system. Subtract a known common head
// from the RHS so the reference does not lose the tiny differential
// part. This direct elimination does not use the production admittances
// or its pairwise flow formula.
std::array<long double,5> constrainedReference(std::span<const JunctionDirectionInput> faces){
    const auto n=faces.size();std::array<std::array<long double,6>,5> rows{};
    std::array<double,4> b{};
    for(std::size_t j=0;j<n;++j){
        const auto& f=faces[j];const auto& x=f.interior;const auto& p=f.sample;
        const double ui=axialSign(f.end)*x.flow/x.area;
        const double dw=(axialSign(f.end)*x.dFlow+(speed(x.area,f.material)-ui)*x.dArea)/x.area;
        b[j]=(p.waveSpeed+p.outflow/p.area)*dw;
        rows[j][j]=p.waveSpeed/p.area+f.resistance/f.material.rho;
        rows[j][n]=1.;rows[n][j]=1.;
    }
    for(std::size_t j=0;j<n;++j)rows[j][n+1]=static_cast<long double>(b[j])-b[0];
    for(std::size_t j=0;j<=n;++j){
        std::size_t pivot=j;
        for(std::size_t k=j+1;k<=n;++k)if(std::abs(rows[k][j])>std::abs(rows[pivot][j]))pivot=k;
        check(rows[pivot][j]!=0.,"singular independent junction system");std::swap(rows[j],rows[pivot]);
        for(std::size_t k=j+1;k<=n;++k){
            const long double factor=rows[k][j]/rows[j][j];
            for(std::size_t c=j;c<=n+1;++c)rows[k][c]-=factor*rows[j][c];
        }
    }
    std::array<long double,5> result{};
    for(std::size_t j=n+1;j-->0;){
        long double value=rows[j][n+1];
        for(std::size_t k=j+1;k<=n;++k)value-=rows[j][k]*result[k];
        result[j]=value/rows[j][j];
    }
    result[n]+=b[0];return result;
}
void cancellationCases(Stats& stats){
    constexpr std::array<int,4> offsets{-2,3,7,-5};
    for(std::size_t n:{2u,3u,4u})for(bool resistance:{false,true})
        for(double common:{-1e6,1.,1e6})for(bool different:{false,true}){
        std::array<JunctionDirectionInput,4> faces{},centered{};
        const double ulp=std::nextafter(common,std::numeric_limits<double>::infinity())-common;
        for(std::size_t j=0;j<n;++j){
            // Powers of two in A and c make the requested b_j exactly
            // representable through the characteristic direction. Unequal
            // areas/resistances give unequal (non-power-of-two) weights.
            const double a=std::ldexp(1.,-15+static_cast<int>(j));
            const FaceMaterial m{a,8480.,1060.}; // c=2 exactly at rest
            const End end=j%2?End::inlet:End::outlet;
            const double contrast=different?offsets[j]*ulp:0.;
            const double r=resistance?(j+1)*m.rho*2./a:0.;
            auto& f=faces[j];
            f={end,{a,0.,0.,axialSign(end)*a*(common+contrast)/2.},m,0.,r,{}};
            f.sample=solveFace(f,0.,0.);centered[j]=f;
            centered[j].interior.dFlow=axialSign(end)*a*contrast/2.;
        }
        const auto span=std::span<const JunctionDirectionInput>(faces.data(),n);
        const auto reference=constrainedReference(span);
        const auto actual=linearizeJunctionSample(span);
        const auto shifted=linearizeJunctionSample(std::span<const JunctionDirectionInput>(centered.data(),n));
        double scale=0.;long double mass=0.,flowScale=0.;
        for(std::size_t j=0;j<n;++j)scale=std::max(scale,std::abs(static_cast<double>(reference[j])));
        for(std::size_t j=0;j<n;++j){
            const auto& f=faces[j];const auto& d=actual.faces[j];
            near(d.dOutflow,static_cast<double>(reference[j]),std::max(1e-300,scale),2e-14,
                stats.cancellationError,"near-common junction constrained flow");
            check(d.dOutflow==shifted.faces[j].dOutflow,"common head shift changed junction flow");
            if(!different)check(d.dOutflow==0.,"common head direction generated junction flow");
            const double dh=(d.dPressure-f.resistance*d.dOutflow)/f.material.rho;
            near(dh,static_cast<double>(reference[n]),std::abs(common),2e-15,
                stats.linearityError,"near-common junction head differential");
            mass+=d.dOutflow;flowScale+=std::abs(d.dOutflow);
        }
        check(std::abs(mass)<=1e-24L+1e-12L*flowScale,"near-common junction mass derivative");
        near(actual.dHead,static_cast<double>(reference[n]),std::abs(common),2e-15,
            stats.linearityError,"near-common junction head");
        ++stats.cancellationCases;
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
    cancellationCases(s);stenosisCases(s);check(s.cases==270&&s.cancellationCases==36,"junction and stenosis coverage");
    std::cout<<std::setprecision(12)<<"junction/stenosis cases="<<s.cases<<" max_scaled_direction_error="<<s.directionError
        <<" max_scaled_constraint_error="<<s.linearityError<<" cancellation_cases="<<s.cancellationCases
        <<" max_scaled_cancellation_error="<<s.cancellationError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
