#pragma once

#include "ReymondWall.hpp"

namespace eon::cardio1d::reymond {

// Eqs. 11–12 at the local reference radius. The stored modes filter flow,
// not pressure gradient. They are independent of the sign of the mean
// velocity. Momentum flux includes the variance even at flow reversal.
struct Flux {
    double wallStress, momentum, stressQ, momentumQ; // last two are d/dQ
    double radiusRatio=1., tractionP=0., momentumP=0.; // d[(R/R0)*tau]/dp and dF/dp
};

// Quadratic interpolation on t in [0,1] through q(-1),q(0),q(1) adds
// -t*(1-t)/2 times the second difference to the linear ramp. The integral
// of this basis against x*exp(-x*(1-t)) has the positive magnitude below.
inline double curvatureWeight(double x, const womersley::Ramp& r) {
    if (x<.01) return x*(1./12.+x*(-1./24.+x*(1./80.+x*(-1./360.+x/2016.))));
    return (r.ramp-.5*r.decay)/x;
}

class FlowHistory {
    bool shear_, convection_, localShear_, localFlux_;
    double invArea_, factor_, previous_;
    womersley::Modes value_{}, decay_{}, ramp_{}, curvature_{};
    double shearBias_=0., shearSlope_=4.;
    double c0_=0., c1_=0., c2_=1./3.;

public:
    FlowHistory(const Settings& s, double radius, double initialFlow)
        : shear_(s.shear==Profile::womersley), convection_(s.convection==Profile::womersley),
          localShear_(!shear_ && s.instantaneousParabolic),
          localFlux_(!convection_ && s.instantaneousParabolic),
          invArea_(1./(std::numbers::pi*radius*radius)), factor_(-s.viscosity*invArea_/radius),
          previous_(initialFlow) {
        const double step=s.dt*s.viscosity/(s.rho*radius*radius);
        if (!(radius>0.) || !(step>0.) || !(factor_<0.) || !std::isfinite(step) ||
            !std::isfinite(factor_) || !std::isfinite(initialFlow))
            throw std::invalid_argument("invalid Reymond flow history");
        value_.fill(initialFlow);
        if (!shear_ && !convection_) return;
        if (convection_) c2_=0.;
        for (std::size_t j=0; j<value_.size(); ++j) {
            const double x=step*womersley::poles[j];
            const womersley::Ramp r(x);
            const double b=s.history==HistoryOrder::quadratic ? curvatureWeight(x,r) : 0.;
            decay_[j]=r.decay;
            curvature_[j]=b;
            ramp_[j]=r.ramp-b;
            if (convection_) c2_+=womersley::weights[j]*ramp_[j]*ramp_[j];
            if (shear_) shearSlope_+=womersley::shearWeights[j]*(r.lag+b);
        }
        prepare(initialFlow);
    }

    // At fixed accepted history the next stress is affine in q, and
    // integral(u^2 dA) is quadratic. Compute coefficients only once per step.
    void prepare(double now) {
        if (!shear_ && !convection_) return;
        c0_=c1_=shearBias_=0.;
        for (std::size_t j=0; j<value_.size(); ++j) {
            const double b=value_[j]+decay_[j]*(now-value_[j])-ramp_[j]*now
                           +curvature_[j]*(now-previous_);
            if (shear_) shearBias_-=womersley::shearWeights[j]*b;
            if (convection_) {
                const double g=womersley::weights[j]*b;
                c0_+=g*b;
                c1_+=2.*g*ramp_[j];
            }
        }
    }
    Flux evaluate(double q) const {
        return {factor_*(shearBias_+shearSlope_*q),
                invArea_*(c0_+q*(c1_+(1.+c2_)*q)),
                factor_*shearSlope_,invArea_*(c1_+2.*(1.+c2_)*q)};
    }
    // In the instantaneous control, F=4 Q^2/(3 A) and 2 pi R tau=-8 pi mu Q/A.
    // The Womersley closures always retain the fixed reference section.
    Flux evaluate(double q, const WallState& wall) const {
        auto f=evaluate(q);
        if (localShear_ || localFlux_) {
            const double ratio=wall.area*invArea_;
            const double slope=wall.derivative/wall.area;
            if (localShear_) {
                f.radiusRatio=std::sqrt(ratio);
                f.wallStress/=ratio*f.radiusRatio;
                f.stressQ/=ratio*f.radiusRatio;
                f.tractionP=-f.radiusRatio*f.wallStress*slope;
            }
            if (localFlux_) {
                f.momentum/=ratio;
                f.momentumQ/=ratio;
                f.momentumP=-f.momentum*slope;
            }
        }
        return f;
    }
    void commit(double now, double next) noexcept {
        if (!shear_ && !convection_) return;
        for (std::size_t j=0; j<value_.size(); ++j)
            value_[j]+=decay_[j]*(now-value_[j])+ramp_[j]*(next-now)+curvature_[j]*(now-previous_);
        previous_=now;
    }
};

// Integrated momentum row and its consistent tangents on a two-node element.
// The wall force exerted on the blood is 2*pi*R*tau (tau<0 for steady Q>0).
struct End {
    WallState wall;
    Flux flux;
    double radius, dqdt;
};
struct Tangent {
    double residual, pL, pR, qL, qR;
};

// Sochi (2010), Eq. 5, on one frustum. Integrate 8*pi*mu*Q/A^2
// with Q and the current radius linear between endpoints. The expressions
// remain regular for equal radii. x=1/sqrt(A_L), y=1/sqrt(A_R).
inline Tangent conicalFriction(double length, double viscosity,
                               const WallState& l, const WallState& r, double qL, double qR) {
    const double x=1./std::sqrt(l.area), y=1./std::sqrt(r.area);
    const double b=8.*std::numbers::pi*viscosity*length*x*y/6.;
    const double xy=b*x*y, left=2.*b*x*x, right=2.*b*y*y;
    const double common=xy*(qL+qR), u=left*qL, v=right*qR;
    return {common+u+v,-.5*(2.*common+3.*u+v)*l.derivative/l.area,
            -.5*(2.*common+u+3.*v)*r.derivative/r.area,xy+left,xy+right};
}

inline Tangent operator+(Tangent a, Tangent b) {
    return {a.residual+b.residual,a.pL+b.pL,a.pR+b.pR,a.qL+b.qL,a.qR+b.qR};
}

inline Tangent momentum(double rho, double halfLength, double k, double pressureDrop,
                        const End& l, const End& r, bool includeShear=true) {
    const double il=rho/l.wall.area, ir=rho/r.wall.area;
    const double mean=.5*(il+ir), jump=r.flux.momentum-l.flux.momentum;
    const double a=includeShear ? 2.*std::numbers::pi/rho : 0.;
    const double al=a*l.radius, ar=a*r.radius;
    const double vl=halfLength*(l.dqdt-al*l.flux.radiusRatio*l.flux.wallStress);
    const double vr=halfLength*(r.dqdt-ar*r.flux.radiusRatio*r.flux.wallStress);
    return {-pressureDrop+il*vl+ir*vr+mean*jump,
            -1.-il*(vl+.5*jump)*(l.wall.derivative/l.wall.area)
              -il*halfLength*al*l.flux.tractionP-mean*l.flux.momentumP,
            1.-ir*(vr+.5*jump)*(r.wall.derivative/r.wall.area)
              -ir*halfLength*ar*r.flux.tractionP+mean*r.flux.momentumP,
            il*halfLength*(k-al*l.flux.radiusRatio*l.flux.stressQ)-mean*l.flux.momentumQ,
            ir*halfLength*(k-ar*r.flux.radiusRatio*r.flux.stressQ)+mean*r.flux.momentumQ};
}

} // namespace eon::cardio1d::reymond
