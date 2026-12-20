#pragma once
// Optional isolated, inviscid 1-D Riemann solver. No network or history updates.
#include "VeinLaw.h"
#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d::shock {
struct U { double a, q; double u() const { return q/a; } };
inline U operator+(U x,U y){return {x.a+y.a,x.q+y.q};}
inline U operator-(U x,U y){return {x.a-y.a,x.q-y.q};}
inline U operator*(double z,U x){return {z*x.a,z*x.q};}
inline bool valid(U x){return x.a>0 && std::isfinite(x.a) && std::isfinite(x.q) && std::isfinite(x.u());}
struct Law {
    double a0,k,pe,rho;
    bool venous=false;
    bool operator==(const Law&) const=default;
    double c(double a) const {return venous?vein::speed(a,a0,k,rho):std::sqrt(.5*k/rho*std::sqrt(a/a0));}
    double phi(double a) const {return venous?vein::phi(a,a0,k,rho):k/(3*rho)*a*std::sqrt(a/a0);}
    double p(double a) const {return pe+(venous?vein::pressure(a,a0,k):k*(std::sqrt(a/a0)-1));}
    double head(U v) const {return p(v.a)/rho+.5*v.u()*v.u();}
    U flux(U v) const {return {v.q,v.q*v.u()+phi(v.a)};}
    double radius(U v) const {return std::abs(v.u())+c(v.a);}
    // [phi]/[A], with the removable singularity factored out.
    double sec(double a,double b) const {
        if(venous){
            const double x=a/a0, y=b/a0;
            double s=1,t=1;
            for(int j=0;j<10;++j){t*=y;s=s*x+t;}
            return k/rho*(10./11*s+3./(std::sqrt(x*y)*(std::sqrt(x)+std::sqrt(y))));
        }
        const double x=std::sqrt(a), y=std::sqrt(b);
        return k/(3*rho*std::sqrt(a0))*(x+y*y/(x+y));
    }
    // Velocity jump f and its derivative with respect to log(area).
    struct Curve { double f,d; };
    Curve wave(double a,double b) const {
        const double ca=c(a);
        if(a<=b){
            if(!venous)return {4*(ca-c(b)),ca};
            return {vein::invariant(a,a0,k,rho)-vein::invariant(b,a0,k,rho),ca};
        }
        double m=sec(a,b), z=std::sqrt(m/(a*b));
        return {(a-b)*z,.5*(b*z+ca*ca/(b*z))};
    }
};
struct Pair { U l,r; double speed; };
inline Pair constant(U v,const Law& m){return {m.flux(v),m.flux(v),m.radius(v)};}

// Exact homogeneous Godunov flux, including a fan spanning xi = x/t = 0.
inline Pair homogeneous(U l,U r,const Law& m){
    if(!valid(l)||!valid(r))throw std::domain_error("invalid Riemann data");
    if(l.a==r.a && l.q==r.q)return constant(l,m);
    double hi=std::max(l.a,r.a),lo=0;
    const double cl=m.c(l.a),cr=m.c(r.a),ul=l.u(),ur=r.u();
    double ct=.5*(cl+cr)-.125*(ur-ul);
    if(!m.venous && ct<=0)throw std::domain_error("vacuum fan not supported");
    auto residual=[&](double a){
        auto x=m.wave(a,l.a),y=m.wave(a,r.a);
        return Law::Curve{x.f+y.f+(ur-ul),x.d+y.d};
    };
    for(int j=0;residual(hi).f<0;++j){
        if(j>=40)throw std::domain_error("star bracket failed");
        hi*=2;
    }
    double a=m.venous?.5*(l.a+r.a):std::min(hi,l.a*std::pow(ct/cl,4));
    for(int j=0;;++j){
        auto v=residual(a);
        if(!std::isfinite(v.f)||!(v.d>0)||j>=70)throw std::domain_error("star solve failed");
        if(std::abs(v.f)<2e-14*(cl+cr+std::abs(ul)+std::abs(ur)))break;
        if(v.f>0)hi=a;else lo=a;
        double next=a*(1-v.f/v.d);
        a=next>lo && next<hi?next:.5*(lo+hi);
    }
    double u=.5*(ul+ur+m.wave(a,r.a).f-m.wave(a,l.a).f),cs=m.c(a);
    double sl=ul-(a>l.a?std::sqrt(a/l.a*m.sec(a,l.a)):cl);
    double sr=ur+(a>r.a?std::sqrt(a/r.a*m.sec(a,r.a)):cr);
    U v{a,a*u};
    if(sl>=0)v=l;
    else if(sr<=0)v=r;
    else if((a<l.a && u-cs>0)||(a<r.a && u+cs<0)){
        bool left=u-cs>0;
        U b=left?l:r;
        double d=left?1.:-1.;
        double low=a,high=b.a;
        for(int j=0;j<52;++j){
            double mid=.5*(low+high);
            if(d*b.u()-m.wave(mid,b.a).f-m.c(mid)>0)low=mid;else high=mid;
        }
        v={high,d*high*m.c(high)};
    }
    return {m.flux(v),m.flux(v),std::max({m.radius(l),m.radius(r),std::abs(sl),std::abs(sr),cs+std::abs(u)})};
}

struct Traces { U l,r; };
// Piecewise constant material. Subcritical, lossless, stationary interface.
// Match discharge and total head. Reject sonic/resonant or failed branches.
inline Traces connect(U l,U r,const Law& ml,const Law& mr){
    auto sub=[](U v,const Law& m){return valid(v)&&std::abs(v.u())<m.c(v.a);};
    if(ml.rho!=mr.rho||!sub(l,ml)||!sub(r,mr))throw std::domain_error("material interface requires subcritical data and common density");
    double a=l.a,b=r.a;
    double qref=std::max(l.a*ml.c(l.a),r.a*mr.c(r.a));
    double href=std::max(ml.c(l.a)*ml.c(l.a),mr.c(r.a)*mr.c(r.a));
    auto states=[&](double x,double y){
        return Traces{{x,x*(l.u()-ml.wave(x,l.a).f)},{y,y*(r.u()+mr.wave(y,r.a).f)}};
    };
    auto norm=[&](Traces t){return std::hypot((t.l.q-t.r.q)/qref,(ml.head(t.l)-mr.head(t.r))/href);};
    for(int j=0;j<40;++j){
        Traces t=states(a,b);
        const double u=t.l.u(),v=t.r.u(),ca=ml.c(a),cb=mr.c(b);
        double d=-ml.wave(a,l.a).d,e=mr.wave(b,r.a).d;
        double x=t.l.q-t.r.q,y=ml.head(t.l)-mr.head(t.r);
        if(norm(t)<2e-14){
            t.l.q=t.r.q=.5*(t.l.q+t.r.q);
            if(!sub(t.l,ml)||!sub(t.r,mr))break;
            return t;
        }
        double aa=a*(u+d),ab=-b*(v+e),ba=ca*ca+u*d,bb=-cb*cb-v*e;
        double det=aa*bb-ab*ba;
        if(!std::isfinite(det)||det==0)break;
        double da=(ab*y-bb*x)/det,db=(ba*x-aa*y)/det;
        bool ok=false;
        for(double w=1;w>=1./65536;w*=.5){
            if(std::max(std::abs(w*da),std::abs(w*db))>2.)continue;
            double an=a*std::exp(w*da),bn=b*std::exp(w*db);
            Traces next=states(an,bn);
            if(sub(next.l,ml)&&sub(next.r,mr)&&norm(next)<norm(t)){
                ok=true;a=an;b=bn;break;
            }
        }
        if(!ok)break;
    }
    throw std::domain_error("no admissible subcritical interface root found");
}
inline Pair face(U l,U r,const Law& ml,const Law& mr){
    if(ml==mr)return homogeneous(l,r,ml);
    auto t=connect(l,r,ml,mr);
    return {ml.flux(t.l),mr.flux(t.r),std::max({ml.radius(l),mr.radius(r),ml.radius(t.l),mr.radius(t.r)})};
}
inline double limited(double a,double b){
    if(a*b<=0)return 0;
    return std::copysign(std::min({1.3*std::abs(a),.5*std::abs(a+b),1.3*std::abs(b)}),a);
}
inline U slope(U l,U v,U r,const Law& m){
    const double u=v.u(),c=m.c(v.a);
    auto project=[&](U d){return U{((u+c)*d.a-d.q)/(2*c),(d.q-(u-c)*d.a)/(2*c)};};
    U x=project(v-l),y=project(r-v);
    double s=limited(x.a,y.a),t=limited(x.q,y.q);
    U h{s+t,(u-c)*s+(u+c)*t};
    if(std::abs(h.a)>1.98*v.a)h=(1.98*v.a/std::abs(h.a))*h;
    return h;
}

// This driver uses prescribed, constant far-field fluxes until the first
// boundary interaction. Never call it as a network junction or WK3 outlet.
class Tube {
    std::vector<U> grad,tmp,trial;
    std::vector<Pair> f;
public:
    int retries=0, firstOrderSteps=0;
    explicit Tube(std::size_t n):grad(n),tmp(n),trial(n),f(n+1){}
    double step(std::vector<U>& y,std::span<const Law> m,U inlet,U outlet,
                double dx,double dtMax,double cfl,bool second=true){
        const auto n=y.size();
        if(n<2||n!=grad.size()||m.size()!=n||!(dx>0&&dtMax>0&&cfl>0&&cfl<=.5)||
           !std::isfinite(dx+dtMax)||!valid(inlet)||!valid(outlet))throw std::invalid_argument("tube grid, boundary or time");
        for(std::size_t j=0;j<n;++j){
            if(!valid(y[j])||!(m[j].k>0&&m[j].a0>0&&m[j].rho>0)||
               !std::isfinite(m[j].k+m[j].a0+m[j].rho+m[j].pe))throw std::invalid_argument("tube law or state");
        }
        auto stage=[&](const std::vector<U>& z,bool high){
            for(std::size_t j=1;j+1<n;++j)
                grad[j]=(high&&m[j-1]==m[j]&&m[j]==m[j+1])?slope(z[j-1],z[j],z[j+1],m[j]):U{};
            f[0]=constant(inlet,m.front());f[n]=constant(outlet,m.back());
            double speed=std::max(f[0].speed,f[n].speed);
            for(std::size_t j=1;j<n;++j){
                f[j]=face(z[j-1]+.5*grad[j-1],z[j]-.5*grad[j],m[j-1],m[j]);
                if(!std::isfinite(f[j].speed))throw std::domain_error("invalid wave speed");
                speed=std::max(speed,f[j].speed);
            }
            return cfl*dx/speed;
        };
        auto advance=[&](const std::vector<U>& z,std::vector<U>& dest,double h){
            for(std::size_t j=0;j<n;++j){
                dest[j]=z[j]-(h/dx)*(f[j+1].l-f[j].r);
                if(!valid(dest[j]))return false;
            }
            return true;
        };
        for(int k=0;k<24;++k){
            bool high=second&&k<4;
            try{
                double dt=std::min(dtMax,.99*stage(y,high));
                if(!(dt>0)||!advance(y,tmp,dt))throw std::domain_error("invalid first stage");
                double cap=stage(tmp,high);
                if(dt>cap*(1+1.e-12)){dtMax=.98*cap;++retries;continue;}
                if(!advance(tmp,trial,dt))throw std::domain_error("invalid second stage");
                for(std::size_t j=0;j<n;++j)trial[j]=.5*y[j]+.5*trial[j];
                y.swap(trial);
                if(!high)++firstOrderSteps;
                return dt;
            }catch(const std::domain_error&){
                ++retries;
                if(k>=4 || !second)dtMax*=.5;
                if(k==23)throw;
            }
        }
        throw std::runtime_error("stage CFL retry limit");
    }
};
} // namespace eon::cardio1d::shock
