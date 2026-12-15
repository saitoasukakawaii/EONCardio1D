#include "eoncardio1d/SpatialTangent.hpp"
#include "HllFlux.h"
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F>void rejects(F f){bool fail=false;try{f();}catch(const std::exception&){fail=true;}check(fail,"invalid tangent input accepted");}
FaceDirection shifted(FaceDirection s,double t){s.area+=t*s.dArea;s.flow+=t*s.dFlow;return s;}
double speed(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::speed(a,m.a0,m.beta,m.rho):std::sqrt(m.beta*std::sqrt(a/m.a0)/2./m.rho);}
double phi(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::phi(a,m.a0,m.beta,m.rho):m.beta*std::pow(a,1.5)/3./m.rho/std::sqrt(m.a0);}
double pressure(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::pressure(a,m.a0,m.beta):m.beta*(std::sqrt(a/m.a0)-1.);}
// Reference evaluates the unfactored, strict native shock divided
// difference and venous two-sided HLL bounds, with no tangent code.
hll::Flux legacy(FaceDirection l,FaceDirection r,FaceMaterial m){
    const double al=l.area,ar=r.area,ql=l.flow,qr=r.flow,ul=ql/al,ur=qr/ar;
    const double cl=speed(al,m),cr=speed(ar,m);
    double sl,sr;
    if(m.kind==WallKind::vein){sl=std::min(ul-cl,ur-cr);sr=std::max(ul+cl,ur+cr);}
    else{
        const double ch=.5*(cr+cl)-.125*(ur-ul);
        const double ah=4*m.a0*std::pow(ch,4.)*std::pow(m.rho/m.beta,2.);
        sl=ul-cl;sr=ur+cr;
        if(ah>al)sl=ul-std::sqrt(ah*al/(ah-al)*(phi(ah,m)-phi(al,m)))/al;
        if(ah>ar)sr=ur+std::sqrt(ah*ar/(ah-ar)*(phi(ah,m)-phi(ar,m)))/ar;
    }
    const double fl=ql*ql/al+phi(al,m),fr=qr*qr/ar+phi(ar,m);
    if(sl>=0.)return {ql,fl};
    if(sr<0.)return {qr,fr};
    return {(sr*ql-sl*qr+sl*sr*(ar-al))/(sr-sl),
            (sr*fl-sl*fr+sl*sr*(qr-ql))/(sr-sl)};
}
struct Stats {double maxValue=0.,maxDerivative=0.;int smooth=0,ties=0,sources=0;};
void near(double a,double b,double scale,double tol,double& worst,const char* why){
    const double err=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(err)||err>tol){std::cerr<<why<<" got="<<a<<" ref="<<b<<" scaled_error="<<err<<'\n';throw std::runtime_error(why);}
    worst=std::max(worst,err);
}
void fluxCheck(FaceDirection l,FaceDirection r,FaceMaterial m,Stats& stats){
    const auto f=hllFaceDirection(l,r,m);const auto ref=legacy(l,r,m);
    const double c=std::max(speed(l.area,m),speed(r.area,m));
    const double sa=m.a0*c,sq=sa*c;
    near(f.area,ref.area,sa,5e-12,stats.maxValue,"strict primal area flux");
    near(f.momentum,ref.momentum,sq,5e-12,stats.maxValue,"strict primal momentum flux");
    if(m.kind==WallKind::artery){
        const auto fast=hll::evaluate(l.area,l.flow,r.area,r.flow,m.a0,m.beta,m.rho);
        near(f.area,fast.area,sa,5e-13,stats.maxValue,"factored primal area flux");
        near(f.momentum,fast.momentum,sq,5e-13,stats.maxValue,"factored primal momentum flux");
    }
    if(!f.smooth)return;
    constexpr double h=2e-5;
    auto derivative=[&](double step){const auto p=legacy(shifted(l,step),shifted(r,step),m),n=legacy(shifted(l,-step),shifted(r,-step),m);return hll::Flux{(p.area-n.area)/(2*step),(p.momentum-n.momentum)/(2*step)};};
    const auto d1=derivative(h),d2=derivative(.5*h);
    near(f.dArea,(4*d2.area-d1.area)/3,sa,2e-7,stats.maxDerivative,"HLL area direction");
    near(f.dMomentum,(4*d2.momentum-d1.momentum)/3,sq,2e-7,stats.maxDerivative,"HLL momentum direction");
    auto l2=l,r2=r;l2.dArea*=2.;l2.dFlow*=2.;r2.dArea*=2.;r2.dFlow*=2.;
    const auto f2=hllFaceDirection(l2,r2,m);
    near(f2.dArea,2*f.dArea,sa,5e-14,stats.maxDerivative,"smooth homogeneity area");
    near(f2.dMomentum,2*f.dMomentum,sq,5e-14,stats.maxDerivative,"smooth homogeneity momentum");
    // Add a direction supported on a single right-face flow component.
    auto l3=l,r3=r;l3.dArea=l3.dFlow=r3.dArea=0.;r3.dFlow=.1*sa;
    const auto f3=hllFaceDirection(l3,r3,m);r.dFlow+=r3.dFlow;
    const auto f4=hllFaceDirection(l,r,m);
    near(f4.dArea,f.dArea+f3.dArea,sa,1e-13,stats.maxDerivative,"smooth additivity area");
    near(f4.dMomentum,f.dMomentum+f3.dMomentum,sq,1e-13,stats.maxDerivative,"smooth additivity momentum");
    ++stats.smooth;
}
double sourceReference(FaceDirection l,FaceDirection r,FaceMaterial ml,FaceMaterial mr,double cf,double dx){
    double geom=0.;
    if(ml.a0!=mr.a0||ml.beta!=mr.beta){
        const double p=.5*(pressure(l.area,ml)+pressure(r.area,mr));
        const auto eq=[&](FaceMaterial m){const double v=m.kind==WallKind::vein?vein::ratioFromPressure(p/m.beta):std::pow(1+p/m.beta,2);return phi(m.a0*v,m);};
        geom=eq(mr)-eq(ml);
    }
    return geom/dx+cf*(l.flow+r.flow)/(l.area+r.area);
}
void sources(FaceMaterial m,Stats& s){
    constexpr double cf=-2.3e-5,dx=.003;
    for(double ratio:{.32,.65,.9,1.1,1.35})for(double velocity:{-.2,0.,.3}){
        FaceDirection l{ratio*m.a0,0.,.1*ratio*m.a0,0.};const double c=speed(l.area,m);
        l.flow=velocity*c*l.area;l.dFlow=.2*c*l.area;
        if(m.kind==WallKind::artery){
            constexpr double db=1.7e5,dk=-2e8;
            const auto ref=[&](FaceDirection x){return cf*x.flow/x.area+x.area/m.rho*(db-2./3.*std::sqrt(x.area)*dk);};
            const auto a=arterialSourceDirection(l,m.rho,cf,db,dk);
            const double der=(ref(shifted(l,1e-5))-ref(shifted(l,-1e-5)))/(2e-5);
            near(a.value,ref(l),1e-8,1e-13,s.maxValue,"ordinary source value");
            near(a.derivative,der,1e-8,2e-7,s.maxDerivative,"ordinary source derivative");++s.sources;
        }
        for(bool tapered:{false,true}){
            FaceMaterial mr=m;if(tapered){mr.a0*=.79;mr.beta*=1.18;}
            FaceDirection r{mr.a0*(ratio+.04),-.15*c*mr.a0,-.13*mr.a0,.07*c*mr.a0};
            const auto a=balancedSourceDirection(l,r,m,mr,cf,dx);
            auto d=[&](double h){return (sourceReference(shifted(l,h),shifted(r,h),m,mr,cf,dx)-sourceReference(shifted(l,-h),shifted(r,-h),m,mr,cf,dx))/(2*h);};
            near(a.value,sourceReference(l,r,m,mr,cf,dx),1e-7,1e-11,s.maxValue,"balanced source value");
            near(a.derivative,(4*d(1e-5)-d(2e-5))/3,1e-7,2e-7,s.maxDerivative,"balanced source derivative");++s.sources;
        }
    }
}
void ties(FaceMaterial m,Stats& s){
    const double a=m.a0,c=speed(a,m);
    const FaceDirection l{a,.1*c*a,.17*a,.13*c*a},r{a,.1*c*a,-.11*a,-.19*c*a};
    const auto f=hllFaceDirection(l,r,m);
    check(!f.smooth,"equal-state branch tie incorrectly marked smooth");
    check(f.frozenWaveSpeeds,"equal-state HLL linearization missing");
    auto close=r;
    close.flow=std::nextafter(l.flow,0.);
    auto leftOnly=l,rightOnly=close;
    leftOnly.dArea=leftOnly.dFlow=rightOnly.dArea=rightOnly.dFlow=0.;
    const auto x=hllFaceDirection(l,rightOnly,m),y=hllFaceDirection(leftOnly,close,m);
    const auto z=hllFaceDirection(l,close,m);
    check(x.frozenWaveSpeeds&&y.frozenWaveSpeeds&&z.frozenWaveSpeeds&&!z.smooth,"HLL tie selection");
    near(z.dArea,x.dArea+y.dArea,a*c,1e-13,s.maxDerivative,"tie linear area");
    near(z.dMomentum,x.dMomentum+y.dMomentum,a*c*c,1e-13,s.maxDerivative,"tie linear momentum");
    close.area=std::nextafter(a,0.);
    const auto unequal=hllFaceDirection(l,close,m);
    check(!unequal.smooth&&!unequal.frozenWaveSpeeds,"unequal-area tie must remain guarded");
    close=r;close.flow+=128.*std::numeric_limits<double>::epsilon()*a*c;
    check(!hllFaceDirection(l,close,m).frozenWaveSpeeds,"excessive flow jump");
    // The strict shock difference loses digits near equal areas. The
    // stable factored production path is the one-sided arterial oracle.
    auto val=[&](double t){auto x=shifted(l,t),y=shifted(r,t);return m.kind==WallKind::artery?hll::evaluate(x.area,x.flow,y.area,y.flow,m.a0,m.beta,m.rho):legacy(x,y,m);};
    const auto b=val(0.),p=val(1e-6),p2=val(5e-7);
    near(f.dArea,2*(p2.area-b.area)/5e-7-(p.area-b.area)/1e-6,a*c,2e-7,s.maxDerivative,"tie right derivative area");
    near(f.dMomentum,2*(p2.momentum-b.momentum)/5e-7-(p.momentum-b.momentum)/1e-6,a*c*c,2e-7,s.maxDerivative,"tie right derivative momentum");++s.ties;
}
}
int main()try{
    Stats s;
    for(auto m:{FaceMaterial{3e-5,8e4,1060.,WallKind::artery},FaceMaterial{3e-5,40.,1060.,WallKind::vein}}){
        for(double a:{.35,.6,.9,1.2})for(double b:{.48,.78,1.05,1.4})
            for(double u:{-.45,-.1,.3})for(double v:{-.35,.15,.4}){
                FaceDirection l{a*m.a0,0.,.12*a*m.a0,0.},r{b*m.a0,0.,-.16*b*m.a0,0.};
                const double cl=speed(l.area,m),cr=speed(r.area,m);
                l.flow=u*l.area*cl;l.dFlow=.23*l.area*cl;r.flow=v*r.area*cr;r.dFlow=-.11*r.area*cr;
                fluxCheck(l,r,m,s);
            }
        sources(m,s);ties(m,s);
    }
    check(s.smooth==288&&s.ties==2&&s.sources==75,"qualification coverage changed");
    const FaceMaterial m{3e-5,8e4,1060.};const FaceDirection l{m.a0,0.,0.,0.};const double nan=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{hllFaceDirection({0.,0.,0.,0.},l,m);});
    rejects([&]{hllFaceDirection({m.a0,0.,nan,0.},l,m);});
    rejects([&]{hllFaceDirection({m.a0,1.,0.,0.},l,m);});
    rejects([&]{hllFaceDirection(l,l,{m.a0,-1.,m.rho});});
    rejects([&]{hllFaceDirection(l,l,{m.a0,m.beta,0.});});
    rejects([&]{arterialSourceDirection(l,m.rho,nan,0.,0.);});
    rejects([&]{balancedSourceDirection(l,l,m,m,0.,0.);});
    rejects([&]{balancedSourceDirection(l,l,m,{m.a0,m.beta,1.},0.,1.);});
    std::cout<<std::setprecision(12)<<"smooth HLL="<<s.smooth<<" ties="<<s.ties<<" sources="<<s.sources<<" invalid=8 max_scaled_value_error="<<s.maxValue<<" max_scaled_direction_error="<<s.maxDerivative<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
