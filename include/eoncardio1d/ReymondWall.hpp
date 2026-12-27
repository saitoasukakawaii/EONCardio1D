#pragma once

#include "Reymond.hpp"
#include "WomersleyMomentum.hpp"
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::cardio1d::reymond {

// Eqs. 3–10. In log relaxation time, the Holenstein creep rate divided by
// its coefficient is the integral of exp(-s/tau)/tau d(log tau). Integrate
// in two panels with 12-point Gauss–Legendre. Advance each convolution
// exactly for a linear ramp between the two elastic areas.
struct CreepRule {
    static constexpr double fast=.00081, slow=.41;
    static constexpr std::size_t size=24;
    struct Term { double tau, weight, decay, ramp; };
    std::array<Term,size> modes{};
    double slope=0.;
    explicit CreepRule(double dt) {
        if (!(dt>0.) || !std::isfinite(dt)) throw std::invalid_argument("invalid creep time step");
        constexpr double x[]={.12523340851146892,.36783149899818019,.58731795428661745,
                              .76990267419430469,.90411725637047486,.98156063424671925};
        constexpr double w[]={.24914704581340279,.23349253653835481,.20316742672306592,
                              .16007832854334623,.10693932599531843,.04717533638651183};
        const double h=.25*std::log(slow/fast);
        std::size_t j=0;
        for (double centre : {1.,3.}) for (double sign : {-1.,1.}) {
            for (std::size_t k=0; k<6; ++k) {
                const double tau=fast*std::exp(h*(centre+sign*x[k]));
                const womersley::Ramp r(dt/tau);
                modes[j++]={tau,w[k]*h,r.decay,r.ramp};
                slope+=w[k]*h*r.ramp;
            }
        }
    }
};

struct WallState {
    double area, elasticArea, derivative;  // d(total A)/dp including this step's creep
};

class Wall {
    static constexpr double ref=100.*mmHg, centre=20.*mmHg, width=30.*mmHg;
    double a0_, ca_, creep_, external_, atanRef_;
    std::array<double,CreepRule::size> delayed_{};
    double elastic_=0., bias_=0., slope_=1.;

    // Subtract the reference state before the hereditary integral. A
    // constant 100 mmHg transmural pressure then leaves A = pi*r_ref^2.
    double deviation(double pressure, double scale, double& derivative) const {
        const double p=pressure-external_, x=(p-centre)/width;
        derivative=scale*ca_*(.4 + 5./(1.+x*x));
        return scale*ca_*(.4*(p-ref) + 5.*width*(std::atan(x)-atanRef_));
    }
public:
    Wall(double radius, double distensibility, double creep, double externalPressure)
        : a0_(std::numbers::pi*radius*radius), ca_(a0_*distensibility), creep_(creep),
          external_(externalPressure), atanRef_(std::atan((ref-centre)/width)) {
        if (!(radius>0.) || !(a0_>0.) || !(ca_>0.) || !(creep>=0.) ||
            !std::isfinite(a0_) || !std::isfinite(ca_) || !std::isfinite(creep) ||
            !std::isfinite(external_))
            throw std::invalid_argument("invalid Reymond material");
    }
    double referenceArea() const { return a0_; }

    WallState initialize(double pressure, double scale=1.) {
        double c;
        elastic_=deviation(pressure,scale,c);
        delayed_.fill(elastic_);
        slope_=1.;
        bias_=creep_*std::log(CreepRule::slow/CreepRule::fast)*elastic_;
        return evaluate(pressure,scale);
    }

    // Prepare an affine function of the NEW elastic area, without modifying
    // any history. Newton may then evaluate the nonlinear law repeatedly.
    void prepare(const CreepRule& rule) {
        if (creep_==0.) return;
        double sum=0.;
        for (std::size_t i=0; i<delayed_.size(); ++i) {
            const auto& r=rule.modes[i];
            const double y=delayed_[i];
            sum+=r.weight*(y+r.decay*(elastic_-y)-r.ramp*elastic_);
        }
        bias_=creep_*sum;
        slope_=1.+creep_*rule.slope;
    }

    WallState evaluate(double pressure, double scale=1.) const {
        double c;
        const double d=deviation(pressure,scale,c);
        const WallState s{a0_+bias_+slope_*d, a0_+d, slope_*c};
        if (!(s.area>0.) || !(s.elasticArea>0.) || !(s.derivative>0.) ||
            !std::isfinite(s.area) || !std::isfinite(s.elasticArea) || !std::isfinite(s.derivative))
            throw std::domain_error("invalid Reymond area or compliance");
        return s;
    }

    void commit(const CreepRule& rule, double elasticArea) noexcept {
        const double d=elasticArea-a0_;
        if (creep_!=0.) for (std::size_t i=0; i<delayed_.size(); ++i) {
            const auto& r=rule.modes[i];
            delayed_[i]+=r.decay*(elastic_-delayed_[i])+r.ramp*(d-elastic_);
        }
        elastic_=d;
    }
};

} // namespace eon::cardio1d::reymond
