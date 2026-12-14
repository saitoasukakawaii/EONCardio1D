#include "eoncardio1d/PortTangent.hpp"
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
PortSample native(End end,Control control,double value,FaceDirection x,FaceMaterial m,double offset){
    return solvePort(end,control,value,x.area,x.flow,m.rho,[&](double a){return invariant(a,m);},
        [&](double a){return speed(a,m);},[&](double a){return pressure(a,m,offset);},[&](double p){return inverse(p,m,offset);});
}
Six values(End end,const PortSample& s,FaceMaterial m){return {s.area,s.pressure,s.outflow,s.waveSpeed,axialSign(end)*s.outflow,s.outflow*s.outflow/s.area+phi(s.area,m)};}
Six values(const PortDirection& p){return {p.face.area,p.sample.pressure,p.sample.outflow,p.sample.waveSpeed,p.flux.area,p.flux.momentum};}
Six directions(const PortDirection& p){return {p.face.dArea,p.dPressure,p.dOutflow,p.dWaveSpeed,p.flux.dArea,p.flux.dMomentum};}
void qualified(Stats& stats){
    for(auto m:{FaceMaterial{3e-5,6e4,1060.},FaceMaterial{3e-5,40.,1060.,WallKind::vein}})
      for(auto end:{End::inlet,End::outlet})for(double ratio:{.45,.85,1.15})for(double fraction:{-.35,0.,.35})
      for(auto control:{Control::pressure,Control::outflow}){
        const double s=axialSign(end),a=m.a0*ratio,c=speed(a,m),u=fraction*c,q=a*u;
        const double ai=1.025*a,ui=u+invariant(a,m)-invariant(ai,m);
        const double offset=m.kind==WallKind::vein?350.:10400.;
        const double cmd=control==Control::pressure?pressure(a,m,offset):q;
        const double da=.07*ai,dq=.09*ai*speed(ai,m),dcmd=control==Control::pressure?.035*m.rho*c*c:.06*a*c;
        const Six scale{a,m.rho*c*c,a*c,c,a*c,a*c*c};
        std::array<Six,4> ds{};
        for(int dir=0;dir<4;++dir){
            const FaceDirection x{ai,s*ai*ui,dir==0||dir==3?da:0.,dir==1||dir==3?dq:0.};
            const double dv=dir==2||dir==3?dcmd:0.;
            const auto p=solvePortDirection(end,control,cmd,dv,x,m,offset);
            const auto ref=native(end,control,cmd,x,m,offset);
            const auto reused=linearizePortSample(end,control,cmd,dv,x,m,offset,ref);
            const auto v=values(p),vr=values(end,ref,m),d=directions(p),dr=directions(reused);
            check(p.face.flow==s*p.sample.outflow&&p.face.dFlow==s*p.dOutflow&&p.flux.smooth,"axial convention");
            if(control==Control::pressure)check(p.dPressure==dv,"pressure direction constraint");
            else check(p.dOutflow==dv,"flow direction constraint");
            near(p.sample.area,a,a,2e-11,stats.valueError,"manufactured area");
            near(p.sample.outflow,q,a*c,2e-11,stats.valueError,"manufactured flow");
            const double dw=(s*x.dFlow+(speed(ai,m)-ui)*x.dArea)/ai;
            const double recovered=(p.dOutflow+(p.sample.waveSpeed-p.sample.outflow/p.sample.area)*p.face.dArea)/p.sample.area;
            near(recovered,dw,c,1e-13,stats.linearityError,"characteristic differential");
            auto sample=[&](double t){auto y=x;y.area+=t*y.dArea;y.flow+=t*y.dFlow;return values(end,native(end,control,cmd+t*dv,y,m,offset),m);};
            const auto hi=sample(2e-5),lo=sample(-2e-5),hp=sample(1e-5),lp=sample(-1e-5);
            for(std::size_t k=0;k<6;++k){
                near(v[k],vr[k],scale[k],2e-11,stats.valueError,"native port value");
                near(d[k],dr[k],scale[k],2e-11,stats.linearityError,"reuse native root direction");
                const double fd=(4*(hp[k]-lp[k])/2e-5-(hi[k]-lo[k])/4e-5)/3;
                near(d[k],fd,scale[k],3e-7,stats.directionError,"native port directional difference");
            }
            auto neg=x;neg.dArea*=-2.;neg.dFlow*=-2.;
            const auto nd=directions(solvePortDirection(end,control,cmd,-2*dv,neg,m,offset));
            for(std::size_t k=0;k<6;++k)near(nd[k],-2*d[k],scale[k],1e-13,stats.linearityError,"homogeneity");
            ds[dir]=d;++stats.cases;
        }
        for(std::size_t k=0;k<6;++k)near(ds[3][k],ds[0][k]+ds[1][k]+ds[2][k],scale[k],1e-13,stats.linearityError,"additivity");
    }
}
void invalid(Stats& stats){
    const auto reject=[&](auto f){bool failed=false;try{f();}catch(const std::exception&){failed=true;}check(failed,"invalid port tangent accepted");++stats.invalid;};
    const FaceMaterial m{3e-5,6e4,1060.};const FaceDirection x{m.a0,0.,1e-7,1e-8};
    const double nan=std::numeric_limits<double>::quiet_NaN(),c=speed(x.area,m);
    reject([&]{solvePortDirection(static_cast<End>(99),Control::pressure,0.,0.,x,m,0.);});
    reject([&]{solvePortDirection(End::inlet,Control::absorbing,0.,0.,x,m,0.);});
    reject([&]{solvePortDirection(End::inlet,Control::impedance,0.,0.,x,m,0.);});
    reject([&]{solvePortDirection(End::inlet,Control::pressure,0.,nan,x,m,0.);});
    reject([&]{solvePortDirection(End::inlet,Control::pressure,nan,0.,x,m,0.);});
    reject([&]{solvePortDirection(End::inlet,Control::pressure,0.,0.,x,m,nan);});
    reject([&]{auto bad=x;bad.area=0.;solvePortDirection(End::inlet,Control::pressure,0.,0.,bad,m,0.);});
    reject([&]{auto bad=m;bad.rho=0.;solvePortDirection(End::inlet,Control::pressure,0.,0.,x,bad,0.);});
    reject([&]{auto bad=x;bad.flow=2*x.area*c;solvePortDirection(End::outlet,Control::pressure,0.,0.,bad,m,0.);});
    reject([&]{auto bad=x;bad.flow=(1.-1e-10)*x.area*c;solvePortDirection(End::outlet,Control::pressure,0.,0.,bad,m,0.);});
    reject([&]{solvePortDirection(End::outlet,Control::pressure,-2*m.beta,0.,x,m,0.);});
    reject([&]{solvePortDirection(End::outlet,Control::outflow,1.,0.,x,m,0.);});
    auto b=native(End::outlet,Control::pressure,0.,x,m,0.);
    reject([&]{auto bad=b;bad.outflow+=1e-7;linearizePortSample(End::outlet,Control::pressure,0.,0.,x,m,0.,bad);});
    reject([&]{auto bad=b;bad.pressure+=1.;linearizePortSample(End::outlet,Control::pressure,0.,0.,x,m,0.,bad);});
    reject([&]{auto bad=b;bad.waveSpeed*=2.;linearizePortSample(End::outlet,Control::pressure,0.,0.,x,m,0.,bad);});
    reject([&]{auto bad=b;bad.dPressureDOutflow=0.;linearizePortSample(End::outlet,Control::pressure,0.,0.,x,m,0.,bad);});
    // Construct a native solution near sonic at the output, while its
    // interior remains comfortably subcritical. The derivative must reject.
    const double a=.8*m.a0,cb=speed(a,m),q=a*cb*(1.-1e-10);
    const double ai=1.2*a,ui=q/a+invariant(a,m)-invariant(ai,m);
    FaceDirection y{ai,ai*ui,1e-7,1e-8};
    check(std::abs(ui)<.99*speed(ai,m),"near sonic fixture interior");
    const double p=pressure(a,m,0.);auto sonic=native(End::outlet,Control::pressure,p,y,m,0.);
    reject([&]{linearizePortSample(End::outlet,Control::pressure,p,0.,y,m,0.,sonic);});
}
}
int main()try{
    Stats s;qualified(s);invalid(s);check(s.cases==288&&s.invalid==17,"coverage");
    std::cout<<std::setprecision(12)<<"port cases="<<s.cases<<" invalid="<<s.invalid<<" max_scaled_value_error="<<s.valueError<<" max_scaled_direction_error="<<s.directionError<<" max_scaled_linearity_error="<<s.linearityError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
