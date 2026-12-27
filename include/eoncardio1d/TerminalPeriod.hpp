#pragma once

#include "TerminalLoad.hpp"
#include <cmath>
#include <stdexcept>

namespace eon::cardio1d {

// A frozen record of outlet flow defines a scalar affine map over a beat.
// g is 1 minus the retained fraction. Accumulate the loss and the response
// to forcing separately to avoid cancellation when the RC time is large.
// This does not assume the next beat of a coupled network repeats that flow.
class TerminalPeriod {
    double tau_, rd_, reservoir_;
    long double loss_=0., retained_=1., offset_=0., inflow_=0., duration_=0.;

    void add(double dt, double g, double decay, long double forcing, double qmean) {
        if (!(g>0. && g<2.) || !std::isfinite(forcing) || !std::isfinite(qmean))
            throw std::domain_error("invalid or unstable WK3 period step");
        loss_+=g*(1.-loss_);
        retained_*=decay;
        if (g<.5) offset_+=forcing-g*offset_;
        else offset_=decay*offset_+forcing;
        inflow_+=static_cast<long double>(qmean)*dt;
        duration_+=dt;
    }
    double ratio(double dt) const {
        const double x=dt/tau_;
        if (!(x>0.) || !std::isfinite(x))
            throw std::domain_error("invalid WK3 period time step");
        return x;
    }

public:
    explicit TerminalPeriod(const TerminalLoad& load)
        : tau_(load.rd*load.compliance), rd_(load.rd), reservoir_(load.reservoir) {
        load.validate();
        if (!(tau_>0.) || !std::isfinite(tau_))
            throw std::invalid_argument("WK3 period map requires a finite positive time constant");
    }

    // Use the accepted terminal flux and actual time step. The explicit
    // Euler response may reverse sign for dt/tau in (1,2).
    void held(double dt, double q, bool exponential) {
        const double x=ratio(dt), g=exponential ? -std::expm1(-x) : x;
        add(dt,g,exponential ? std::exp(-x) : 1.-x,g*(static_cast<long double>(rd_)*q),q);
    }

    // Exact RC response to linear segments of the prescribed inlet.
    // Used only as a starting estimate with the requested flow split.
    void linear(double dt, double q0, double q1) {
        const double x=ratio(dt), g=-std::expm1(-x);
        const double ramp=x<.001 ? x*(.5+x*(-1./6.+x*(1./24.+x*(-1./120.+x/720.))))
                                  : 1.-g/x;
        const double decay=std::exp(-x);
        const double start=x<.5 ? g-ramp : g/x-decay;
        add(dt,g,decay,static_cast<long double>(rd_)*(start*q0+ramp*q1),.5*q0+.5*q1);
    }

    double tau() const { return tau_; }
    double duration() const { return static_cast<double>(duration_); }
    double retained() const { return static_cast<double>(retained_); }
    double meanFlow() const {
        if (!(duration_>0.)) throw std::logic_error("empty WK3 period");
        return static_cast<double>(inflow_/duration_);
    }
    double periodicPc() const {
        if (!(loss_>0.)) throw std::logic_error("empty or singular WK3 period");
        const double result=reservoir_+static_cast<double>(offset_/loss_);
        if (!std::isfinite(result)) throw std::domain_error("invalid periodic WK3 pressure");
        return result;
    }
    double endPc(double start) const {
        if (!std::isfinite(start)) throw std::domain_error("invalid starting WK3 pressure");
        const long double delta=static_cast<long double>(start)-reservoir_;
        const double result=loss_<.5 ? start+static_cast<double>(offset_-loss_*delta)
                                     : reservoir_+static_cast<double>(offset_+retained_*delta);
        if (!std::isfinite(result)) throw std::domain_error("invalid replayed WK3 pressure");
        return result;
    }
};

} // namespace eon::cardio1d
