#include "eoncardio1d/TerminalPortTangent.hpp"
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
double inverseI(double i,FaceMaterial m){
    if(m.kind==WallKind::vein)return vein::areaFromInvariant(i,m.a0,m.beta,m.rho);
    return 4*m.a0*std::pow(speed(m.a0,m)+i/4,4)*std::pow(m.rho/m.beta,2);
}
PortSample native(End end,TerminalCommandDirection cmd,FaceDirection x,FaceMaterial m,double offset){
    const auto inv=[&](double a){return invariant(a,m);};
    const auto c=[&](double a){return speed(a,m);};
    const auto p=[&](double a){return pressure(a,m,offset);};
    return cmd.control==Control::impedance?
        solveImpedancePort(end,cmd.value,cmd.impedance,x.area,x.flow,m.rho,inv,c,p):
        solveAbsorbingPort(end,cmd.value,x.area,x.flow,m.rho,inv,c,p,
            [&](double v){return inverse(v,m,offset);},[&](double i){return inverseI(i,m);});
}
Six values(End end,const PortSample& s,FaceMaterial m){return {s.area,s.pressure,s.outflow,s.waveSpeed,axialSign(end)*s.outflow,s.outflow*s.outflow/s.area+phi(s.area,m)};}
Six values(const PortDirection& p){return {p.face.area,p.sample.pressure,p.sample.outflow,p.sample.waveSpeed,p.flux.area,p.flux.momentum};}
Six directions(const PortDirection& p){return {p.face.dArea,p.dPressure,p.dOutflow,p.dWaveSpeed,p.flux.dArea,p.flux.dMomentum};}
void qualified(Stats& stats){
    for(auto m:{FaceMaterial{3e-5,6e4,1060.},FaceMaterial{3e-5,40.,1060.,WallKind::vein}})
      for(auto end:{End::inlet,End::outlet})for(double ratio:{.45,.85,1.15})for(double fraction:{-.35,0.,.35})
      for(int mode=0;mode<4;++mode){
        const double s=axialSign(end),a=m.a0*ratio,c=speed(a,m),u=fraction*c,q=a*u;
        const double ai=1.025*a,ui=u+invariant(a,m)-invariant(ai,m);
        const double offset=m.kind==WallKind::vein?350.:10400.;
        const double z=mode<2?0.:(mode==2?.25:4.)*m.rho*c/a;
        const auto ctrl=mode==0?Control::absorbing:Control::impedance;
        const double cmd=mode==0?pressure(inverseI(invariant(a,m)-u,m),m,offset):pressure(a,m,offset)-z*q;
        const Six scale{a,m.rho*c*c,a*c,c,a*c,a*c*c};
        std::array<Six,5> ds{};
        for(int dir=0;dir<5;++dir){
            const FaceDirection x{ai,s*ai*ui,dir==0||dir==4?.07*ai:0.,dir==1||dir==4?.09*ai*speed(ai,m):0.};
            const double dv=dir==2||dir==4?.035*m.rho*c*c:0.,dz=dir==3||dir==4?.15*z:0.;
            const TerminalCommandDirection command{ctrl,cmd,dv,z,dz};
            const auto p=solveTerminalPortDirection(end,command,x,m,offset);
            const auto ref=native(end,command,x,m,offset);
            const auto reused=linearizeTerminalPortSample(end,command,x,m,offset,ref);
            const auto v=values(p),vr=values(end,ref,m),d=directions(p),dr=directions(reused);
            check(p.face.flow==s*p.sample.outflow&&p.face.dFlow==s*p.dOutflow&&p.flux.smooth,"axial convention");
            near(p.sample.area,a,a,2e-9,stats.valueError,"manufactured area");
            near(p.sample.outflow,q,a*c,2e-9,stats.valueError,"manufactured flow");
            if(ctrl==Control::impedance)
                near(p.dPressure,dv+z*p.dOutflow+p.sample.outflow*dz,m.rho*c*c,1e-12,stats.linearityError,"impedance differential");
            else {
                const double ar=inverse(cmd,m,offset);
                const double incoming=(p.dOutflow-(p.sample.outflow/p.sample.area+p.sample.waveSpeed)*p.face.dArea)/p.sample.area;
                near(incoming,-dv/(m.rho*speed(ar,m)),c,1e-12,stats.linearityError,"absorbing differential");
            }
            auto sample=[&](double t){auto y=x;y.area+=t*y.dArea;y.flow+=t*y.dFlow;
                auto b=command;b.value+=t*dv;b.impedance+=t*dz;
                return values(end,native(end,b,y,m,offset),m);};
            constexpr double h=1e-3;
            const auto hi=sample(h),lo=sample(-h),hp=sample(h/2),lp=sample(-h/2);
            for(std::size_t k=0;k<6;++k){
                near(v[k],vr[k],scale[k],2e-9,stats.valueError,"native terminal value");
                near(d[k],dr[k],scale[k],2e-9,stats.linearityError,"reuse native terminal direction");
                const double fd=(4*(hp[k]-lp[k])/h-(hi[k]-lo[k])/(2*h))/3;
                near(d[k],fd,scale[k],3e-7,stats.directionError,"native terminal directional difference");
            }
            auto neg=x;neg.dArea*=-2.;neg.dFlow*=-2.;
            auto negcmd=command;negcmd.dValue*=-2.;negcmd.dImpedance*=-2.;
            const auto nd=directions(solveTerminalPortDirection(end,negcmd,neg,m,offset));
            for(std::size_t k=0;k<6;++k)near(nd[k],-2*d[k],scale[k],1e-12,stats.linearityError,"homogeneity");
            ds[dir]=d;++stats.cases;
        }
        for(std::size_t k=0;k<6;++k)near(ds[4][k],ds[0][k]+ds[1][k]+ds[2][k]+ds[3][k],scale[k],1e-12,stats.linearityError,"additivity");
    }
}
void invalid(Stats& stats){
    const auto reject=[&](auto f){bool failed=false;try{f();}catch(const std::exception&){failed=true;}check(failed,"invalid terminal tangent accepted");++stats.invalid;};
    const FaceMaterial m{3e-5,6e4,1060.};const FaceDirection x{m.a0,0.,1e-7,1e-8};
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const TerminalCommandDirection cmd{Control::impedance,0.,0.,1e8,0.};
    const auto solve=[&](TerminalCommandDirection b){return solveTerminalPortDirection(End::outlet,b,x,m,0.);};
    reject([&]{auto b=cmd;b.impedance=-1.;solve(b);});
    reject([&]{auto b=cmd;b.impedance=nan;solve(b);});
    reject([&]{auto b=cmd;b.dImpedance=nan;solve(b);});
    reject([&]{auto b=cmd;b.impedance=0.;b.dImpedance=1.;solve(b);});
    reject([&]{auto b=cmd;b.control=Control::absorbing;solve(b);});
    reject([&]{auto b=cmd;b.control=Control::pressure;solve(b);});
    reject([&]{auto b=cmd;b.value=nan;solve(b);});
    reject([&]{auto b=cmd;b.dValue=nan;solve(b);});
    reject([&]{solveTerminalPortDirection(End::outlet,{Control::absorbing,-2*m.beta,0.},x,m,0.);});
    reject([&]{auto y=x;y.flow=(1.-1e-10)*x.area*speed(x.area,m);solveTerminalPortDirection(End::outlet,cmd,y,m,0.);});
    const auto nativeSample=solve(cmd).sample;
    reject([&]{auto b=cmd;b.value=1.;linearizeTerminalPortSample(End::outlet,b,x,m,0.,nativeSample);});
    reject([&]{auto bad=nativeSample;bad.waveSpeed*=2.;linearizeTerminalPortSample(End::outlet,cmd,x,m,0.,bad);});
    reject([&]{auto bad=nativeSample;bad.outflow+=1e-7;linearizeTerminalPortSample(End::outlet,cmd,x,m,0.,bad);});
    reject([&]{linearizeTerminalPortSample(End::outlet,{Control::absorbing,1.,0.},x,m,0.,nativeSample);});
}
}
int main()try{
    Stats s;qualified(s);invalid(s);check(s.cases==720&&s.invalid==14,"terminal coverage");
    std::cout<<std::setprecision(12)<<"terminal port cases="<<s.cases<<" invalid="<<s.invalid
        <<" max_scaled_value_error="<<s.valueError<<" max_scaled_direction_error="<<s.directionError
        <<" max_scaled_linearity_error="<<s.linearityError<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
