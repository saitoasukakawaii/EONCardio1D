#pragma once
#include "CuffLaw.hpp"
#include <VeinLaw.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <optional>
#include <stdexcept>

// Coordinates point from the junction into each tube. Thus a parent has
// reversed velocity, and admissible waves move to the right on every ray.
namespace eon::cardio1d::jrs {
enum class Law { artery, vein, cuff };
enum class Wave { unchanged, rarefaction, shock, sonic, incident, transmitted };
struct Tube {
    Law law;
    double a0, beta, rho, offset; // m^2, Pa, kg/m^3, Pa (incl. reference pressure)
    CuffLaw cuff{};
    double pressure(double a) const {
        if (law==Law::cuff) return offset+cuff.pressure(a,a0);
        if (law==Law::vein) return offset+vein::pressure(a,a0,beta);
        return offset+beta*(std::sqrt(a/a0)-1.);
    }
    double c(double a) const {
        if (law==Law::cuff) return cuff.speed(a,a0,rho);
        if (law==Law::vein) return vein::speed(a,a0,beta,rho);
        return std::sqrt(.5*beta/rho*std::sqrt(a/a0));
    }
    double invariant(double a) const {
        if (law==Law::cuff) return cuff.invariant(a,a0,rho);
        if (law==Law::vein) return vein::invariant(a,a0,beta,rho);
        return 4.*c(a);
    }
    double phi(double a) const {
        if (law==Law::cuff) return cuff.phi(a,a0,rho);
        if (law==Law::vein) return vein::phi(a,a0,beta,rho);
        return beta/(3.*rho)*a*std::sqrt(a/a0);
    }
    double upper() const {
        return law==Law::cuff ? a0*cuff.wall.limit() : std::numeric_limits<double>::infinity();
    }
};

struct Ray {
    Tube tube;
    double area, velocity;
    double resistance=0., loss=0., inflowLoss=0.; // Pa s/m^3, dimensionless referenced to initial face
    double splitWeight=0.; // positive only on geometry-selected daughter rays
};
struct Trace {
    double area, velocity, speed, head, q, slope, waveSpeed;
    Wave wave;
    double index() const { return velocity/speed; }
};

struct Solution {
    std::array<Trace,4> face{};
    double head=0., imbalance=0., dissipatedPower=0., constraintPower=0.;
    int iterations=0;
};

// Solve one outgoing wave curve in log-area. For an incoming supercritical
// state the first admissible compression is a stationary hydraulic jump.
class Curve {
    Ray r;
    double ci, ii, fi, ceiling, lower;
    Trace floor{}, initial{};
public:
    Trace at(double a) const {
        const auto& t=r.tube;
        const double c=t.c(a), da=a-r.area;
        double u=r.velocity, du=c, s=u+c; // du = d u / d log A
        Wave wave=Wave::unchanged;
        if (da<=0.) {
            if (da<0.) {
                u+=t.invariant(a)-ii;
                wave=Wave::rarefaction;
            }
            s=u+c;
        } else {
            // RH on this homogeneous ray only. Local series avoids the
            // subtraction of two almost equal momentum potentials.
            if (da<1.e-7*r.area) {
                const double cm=t.c(r.area+.5*da);
                u+=cm*da/std::sqrt(a*r.area);
            } else {
                const double df=t.phi(a)-fi;
                const double jump=std::sqrt(df*da/(a*r.area));
                u+=jump;
                du=.5*jump*(a*c*c/df+r.area/da);
            }
            s=r.velocity+a*((u-r.velocity)/da);
            if (da<1.e-7*r.area) s=r.velocity+t.c(r.area+.5*da)*std::sqrt(a/r.area);
            wave=Wave::shock;
        }
        const double q=a*u, dq=a*(u+du);
        const double k=.5*t.rho*(r.loss+(q<0?r.inflowLoss:0.))/(r.area*r.area);
        const double h=t.pressure(a)+.5*t.rho*u*u+(r.resistance+k*std::abs(q))*q;
        const double dh=t.rho*(c*c+u*du)+(r.resistance+2*k*std::abs(q))*dq;
        if (!(a>0 && a<t.upper() && c>0 && std::isfinite(h) && std::isfinite(s) &&
              std::isfinite(c) && std::isfinite(dh) && std::isfinite(q)))
            throw std::domain_error("JRS: invalid wave state");
        return {a,u,c,h,q,dh,s,wave};
    }
    explicit Curve(const Ray& ray):r(ray) {
        const auto& t=r.tube;
        if (t.law==Law::cuff) t.cuff.wall.validate();
        if (!(t.rho>0 && t.a0>0 && t.beta>0 && r.area>0 && r.area<t.upper() &&
              r.resistance>=0 && r.loss>=0 && r.inflowLoss>=0 && std::isfinite(r.velocity) &&
              std::isfinite(t.a0) && std::isfinite(t.rho) && std::isfinite(t.beta) &&
              std::isfinite(r.resistance) && std::isfinite(r.loss) && std::isfinite(r.inflowLoss)))
            throw std::invalid_argument("JRS: invalid ray");
        ci=t.c(r.area); ii=t.invariant(r.area); fi=t.phi(r.area);
        ceiling=t.law==Law::cuff ? t.upper()*(1.-1e-13) : r.area*1e12;
        initial=at(r.area);
        double a=r.area, b=a;
        if (r.velocity < -ci) {
            do {
                if (b>=ceiling) throw std::domain_error("JRS: no stationary shock in wall domain");
                b=std::min(2*b,ceiling);
            } while (at(b).waveSpeed<0.);
        } else {
            if (t.law==Law::artery && r.velocity>=4*ci)
                throw std::domain_error("JRS: vacuum beyond elastic wall model");
            if (t.law==Law::artery) {
                a=b=r.area*std::pow((4.-r.velocity/ci)/5.,4);
            } else if (t.law==Law::cuff && ii-r.velocity<=t.c(t.a0)) {
                a=b=t.a0*std::exp((ii-r.velocity)/t.c(t.a0)-1.);
            } else {
                while (at(a).waveSpeed>0.) {
                    a*=.5;
                    if (a<r.area*1e-24) throw std::domain_error("JRS: unresolved throat");
                }
            }
        }
        for (int k=0;k<55 && a<b;++k) {
            const double m=.5*(a+b);
            if (m==a||m==b) break;
            if (at(m).waveSpeed<0.) a=m; else b=m;
        }
        lower=b;
        floor=at(lower);
    }
    double head() const {return initial.head;}
    double minimum() const {return floor.head;}
    Trace limitingTrace() const {return floor;}
    bool incoming() const { return r.velocity < -ci; }
    Trace trace(double h,bool freeze=false) const {
        if (h<=floor.head || (freeze && incoming())) {
            Trace v=r.velocity < -ci ? initial : floor;
            v.wave=r.velocity < -ci ? Wave::incident : Wave::sonic;
            return v;
        }
        double lo=lower,hi=std::max(lower,r.area);
        while (at(hi).head<h) {
            if (hi>=ceiling) throw std::domain_error("JRS: requested head exceeds wall domain");
            hi=std::min(ceiling,hi*1.5);
        }
        double a=std::clamp(r.area,lo,hi);
        for(int k=0;k<84;++k) {
            Trace v=at(a);
            const double f=v.head-h;
            if (std::abs(f)<2e-11+2e-14*std::abs(h)) return v;
            if (f>0.) hi=a; else lo=a;
            const double next=v.slope>0. ? a*(1.-f/v.slope) : lo;
            const double candidate=(next>lo && next<hi) ? next : .5*(lo+hi);
            if (candidate==lo || candidate==hi) {
                // At high pressure an area ULP can span several pressure
                // ULPs. Use the nearest representable bracket endpoint to
                // guide the outer solve. Audit the accepted head separately.
                const auto left=at(lo),right=at(hi);
                return std::abs(left.head-h)<std::abs(right.head-h)?left:right;
            }
            a=candidate;
        }
        throw std::runtime_error("JRS: head inversion did not converge");
    }
    double admittance(const Trace& v) const {
        if (v.wave==Wave::sonic || v.wave==Wave::incident) return 0.;
        if (v.wave!=Wave::shock || v.area-r.area<1.e-7*r.area)
            return 1./(r.tube.rho*v.speed/v.area+r.resistance+
                r.tube.rho*(r.loss+(v.q<0?r.inflowLoss:0.))*std::abs(v.q)/(r.area*r.area));
        const double du=.5*(v.velocity-r.velocity)*(v.area*v.speed*v.speed/
            (r.tube.phi(v.area)-fi)+r.area/(v.area-r.area));
        return v.area*(v.velocity+du)/v.slope;
    }
    void audit(const Trace& v) const {
        const double eps=1.e-9*(1.+std::abs(v.velocity)+v.speed+ci);
        if (v.wave==Wave::incident) {
            if (r.velocity>=-ci || v.q!=initial.q) throw std::runtime_error("JRS: incident mismatch");
            return;
        }
        if (v.waveSpeed < -eps) throw std::runtime_error("JRS: wave enters junction");
        if (v.wave==Wave::shock) {
            if (v.waveSpeed>v.velocity+v.speed+eps || v.waveSpeed<r.velocity+ci-eps ||
                v.waveSpeed<v.velocity-v.speed-eps)
                throw std::runtime_error("JRS: shock fails Lax entropy check");
        } else if (v.waveSpeed>r.velocity+ci+eps)
            throw std::runtime_error("JRS: inadmissible rarefaction");
    }
};

inline Solution solve(std::span<const Ray> rays) {
    const auto n=rays.size();
    if (n<2 || n>4) throw std::invalid_argument("JRS: expected two to four rays");
    std::array<std::optional<Curve>,4> curves;
    for (std::size_t j=0;j<n;++j) curves[j].emplace(rays[j]);
    const bool through=n==2 && ((curves[0]->incoming() && rays[1].velocity>rays[1].tube.c(rays[1].area))
        || (curves[1]->incoming() && rays[0].velocity>rays[0].tube.c(rays[0].area)));
    // Prefer the causally fixed incoming state for supercritical through-flow.
    // If back pressure destroys the outgoing supercritical branch, try a jump.
    for (int pass=through?0:1; pass<2; ++pass) {
        double lo=curves[0]->minimum(),hi=curves[0]->head(),h=0.;
        for (std::size_t j=0;j<n;++j) {
            if (rays[j].tube.rho!=rays[0].tube.rho) throw std::invalid_argument("JRS: inconsistent density");
            lo=std::min(lo,curves[j]->minimum());
            hi=std::max(hi,curves[j]->head());
            h+=curves[j]->head()/n;
        }
        Solution result;
        h=std::clamp(h,lo,hi);
        bool bracketed=false;
        for (int k=1;k<=95;++k) {
            double f=0.,scale=0.,derivative=0.;
            for(std::size_t j=0;j<n;++j) {
                auto& v=result.face[j];
                v=curves[j]->trace(h,pass==0);
                f+=v.q; scale+=std::abs(v.q);
                derivative+=curves[j]->admittance(v);
            }
            if (std::abs(f)<=1e-15+2.e-12*scale) {
                if (pass==0 && result.face[curves[0]->incoming()?1:0].index()<1.) break;
                result.head=h; result.iterations=k; result.imbalance=f;
                for (std::size_t j=0;j<n;++j) {
                    const auto& v=result.face[j]; const auto& t=rays[j].tube;
                    curves[j]->audit(v);
                    const auto& r=rays[j];
                    const double loss=r.loss+(v.q<0?r.inflowLoss:0.);
                    const double drop=(r.resistance+.5*t.rho*loss*std::abs(v.q)/(r.area*r.area))*v.q;
                    result.dissipatedPower+=drop*v.q;
                    if (v.wave==Wave::sonic || v.wave==Wave::incident)
                        result.constraintPower+=(h-v.head)*v.q;
                    else {
                        // Pressure resolution is |dH/d(log A)| times relative
                        // area resolution. Keep a hard cap even at the wall pole.
                        const double ulp=2.*std::numeric_limits<double>::epsilon()*std::abs(v.slope);
                        const double tolerance=1.e-7+1.e-12*std::abs(h)+std::min(ulp,1.e-9*std::abs(h));
                        if (std::abs(v.head-h)>tolerance)
                            throw std::runtime_error("JRS: total pressure residual");
                    }
                }
                if (!std::isfinite(result.constraintPower) || !std::isfinite(result.dissipatedPower))
                    throw std::runtime_error("JRS: nonfinite junction work");
                return result;
            }
            if (f<0.) {
                lo=h;
                if (!bracketed && h>=hi) hi+=std::max(1.,std::abs(hi)+1.);
            } else {hi=h; bracketed=true;}
            const double next=derivative>0. ? h-f/derivative : lo;
            h=(next>lo && next<hi) ? next : (bracketed?.5*(lo+hi):hi);
        }
    }
    throw std::runtime_error("JRS: no conservative junction trace");
}
} // namespace eon::cardio1d::jrs
