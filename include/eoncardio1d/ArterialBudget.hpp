#pragma once
#include "Artery.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

// Observers for the ordinary elastic, unit momentum correction arterial model.
// Integrate the *continuous* balances using actual numerical flux states. These
// are convergence diagnostics, not additional equations in the time integrator.
namespace eon::cardio1d::budget {
struct Face {
    double q, head;
    double power() const { return q*head; }
};

inline Face boundary(const Artery& v, bool out) {
    const int i=out ? v.M : 0;
    const double a=out ? v.AMStar : v.A0Star, q=out ? v.QMStar : v.Q0Star;
    if (!(a>0.) || !std::isfinite(a))
        throw std::domain_error("Invalid boundary area on "+v.name);
    const double u=q/a;
    const double p=v.getPressure(a,v.A0Interface[i],v.betaInterface[i],
                                 out ? v.Pext.back() : v.Pext.front(),v.Pdiastole);
    const Face f{q,p+.5*v.rho*u*u};
    if (!std::isfinite(f.head) || !std::isfinite(f.power()))
        throw std::domain_error("Invalid boundary flux on "+v.name);
    return f;
}

// Integral of p(a,x) da from the reference area plus kinetic energy.
// The factored expression avoids cancellation near the reference state.
inline double energy(const Artery& v) {
    double total=0.;
    for (int i=0;i<v.M;++i) {
        const double a=v.Aold[i], q=v.Qold[i], a0=v.A0[i], s=std::sqrt(a/a0);
        total+=.5*v.rho*q*q/a+(v.Pdiastole+v.Pext[i])*(a-a0)
              +v.beta[i]*a0*(s-1.)*(s-1.)*(2.*s+1.)/3.;
    }
    if (!std::isfinite(total*v.dx))
        throw std::domain_error("Invalid mechanical energy on "+v.name);
    return v.dx*total;
}

struct State {
    double impulse=0., drag=0., power=0.;
    explicit State(const Artery& v) {
        // Momentum in velocity form: rho u_t + H_x = rho Cf u/A.
        for (int i=0;i<v.M;++i) {
            const double a=v.Aold[i], u=v.Qold[i]/a;
            impulse+=u;
            drag+=u/a;
            power+=u*u;
        }
        impulse*=v.rho*v.dx;
        drag*=-v.rho*v.Cf*v.dx;
        power*=-v.rho*v.Cf*v.dx;
        if (!std::isfinite(impulse) || !std::isfinite(drag) || !std::isfinite(power) || power<0.)
            throw std::domain_error("Invalid velocity integral on "+v.name);
    }
};

struct Vessel {
    State previous;
    double startEnergy, startImpulse;
    Face inlet{}, outlet{};
    long double head=0., drag=0., absoluteDefect=0., work=0., dissipation=0.;

    explicit Vessel(const Artery& v)
        :previous(v),startEnergy(energy(v)),startImpulse(previous.impulse) {}

    void step(const Artery& v, double dt) {
        const State current(v);
        inlet=boundary(v,false);
        outlet=boundary(v,true);
        const double dh=dt*(inlet.head-outlet.head);
        const double friction=.5*dt*(previous.drag+current.drag);
        head+=dh;
        drag+=friction;
        absoluteDefect+=std::abs(dh-friction-(current.impulse-previous.impulse));
        work+=dt*(inlet.power()-outlet.power());
        dissipation+=.5*dt*(previous.power+current.power);
        previous=current;
    }
    void reset(double endEnergy) {
        startEnergy=endEnergy;
        startImpulse=previous.impulse;
        head=drag=absoluteDefect=work=dissipation=0.;
    }
};

// k3 q_n (q_n-q_{n-1}) is a storage increment plus a nonnegative
// backward-Euler term. Use the saved pre-step q even at a cycle boundary.
struct Lesion {
    double k1, k2, k3, initial, previous;
    long double viscous=0., separation=0., backwardEuler=0., work=0.;
    double peakDrop=0., peakError=0.;

    Lesion(double linear, double quadratic, double inertia, double flow)
        :k1(linear),k2(quadratic),k3(inertia),initial(flow),previous(flow) {}
    void step(Face upstream, Face downstream, double dt) {
        const double q=upstream.q, delta=q-previous, drop=upstream.head-downstream.head;
        const double linear=k1*q, quadratic=k2*q*std::abs(q);
        const double error=drop-linear-quadratic-k3*delta/dt;
        if (!std::isfinite(error)) throw std::domain_error("Invalid stenosis head loss");
        peakDrop=std::max(peakDrop,std::abs(drop));
        peakError=std::max(peakError,std::abs(error));
        work+=dt*q*drop;
        viscous+=dt*q*linear;
        separation+=dt*q*quadratic;
        backwardEuler+=.5*k3*delta*delta;
        previous=q;
    }
    double storage() const { return .5*k3*(previous-initial)*(previous+initial); }
    void reset() { *this=Lesion{k1,k2,k3,previous}; }
};
} // namespace eon::cardio1d::budget
