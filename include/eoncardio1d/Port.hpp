#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace eon::cardio1d {
// SI units. Flow is positive OUT of the 1D domain at either end.
enum class End { inlet, outlet };
enum class Control { pressure, outflow, absorbing, impedance };
// absorbing: reference pressure at zero flow. impedance: p = value + impedance*q,
// where q is outward flow and impedance has units Pa s/m^3.
struct PortCommand { std::size_t node; Control control; double value; double impedance=0.; };
struct PortSample {
    double area, pressure, outflow, waveSpeed;
    double dPressureDOutflow; // local characteristic tangent, not a global Jacobian
};
inline double axialSign(End end) { return end == End::inlet ? -1.0 : 1.0; }
// Conversion helpers for EONCardio0D (mmHg, mL, s). No implicit conversion.
inline constexpr double pascalsPerMmHg = 133.322387415;
inline constexpr double pressureToSI(double mmHg) { return mmHg*pascalsPerMmHg; }
inline constexpr double pressureToMmHg(double pa) { return pa/pascalsPerMmHg; }
inline constexpr double flowToSI(double mlPerSecond) { return mlPerSecond*1e-6; }
inline constexpr double flowToMlPerSecond(double cubicMetresPerSecond) { return cubicMetresPerSecond*1e6; }


// w = outward velocity + I(A), I'(A) = c(A)/A. With a frozen velocity
// variance D, c^2 = c_wall^2 + D but A dp/dA stays rho*c_wall^2.
// Keep the outgoing characteristic from the reconstructed interior face.
// All laws refer to that face, including its external/reference pressure.
template<class Invariant, class Speed, class Pressure, class AreaFromPressure>
PortSample solvePort(End end, Control control, double value, double interiorArea,
                     double interiorAxialFlow, double rho, Invariant invariant,
                     Speed wallSpeed, Pressure pressure, AreaFromPressure inverse,
                     double variance = 0.) {
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    if (!positive(interiorArea) || !positive(rho) || !std::isfinite(value) ||
        !std::isfinite(interiorAxialFlow) || !std::isfinite(variance) || variance < 0.)
        throw std::invalid_argument("invalid port input");
    const auto speed = [&](double a) {
        const double c = wallSpeed(a);
        return variance == 0. ? c : std::sqrt(c*c+variance);
    };
    const double u0 = axialSign(end)*interiorAxialFlow/interiorArea;
    const double c0 = speed(interiorArea);
    const double w = u0 + invariant(interiorArea);
    if (!positive(c0) || !std::isfinite(w) || std::abs(u0) >= c0)
        throw std::runtime_error("port interior is not subcritical");
    double a = interiorArea, q = 0;
    if (control == Control::pressure) {
        a = inverse(value);
        if (!positive(a) || !std::isfinite(pressure(a)) ||
            std::abs(pressure(a)-value) > 1e-8*std::max(1.0,std::abs(value)))
            throw std::runtime_error("pressure outside invertible wall-law branch");
        q = a*(w-invariant(a));
    } else if (control == Control::outflow) {
        q = value;
        bool converged = false;
        // Solve Q(A)=A*(w-I(A)) on the connected subcritical branch.
        // Unlike q/A+I(A)=w, the starting guess A0 is always admissible,
        // even if the commanded reverse flow would be supercritical at A0.
        for (int i=0; i<100; ++i) {
            const double u = w-invariant(a), c = speed(a), f = a*u-q;
            if (!positive(c) || !std::isfinite(f) || std::abs(u) >= c)
                throw std::runtime_error("flow command left subcritical branch");
            const double tol = 1e-12*std::max(std::abs(q),a*c);
            if (std::abs(f) <= tol) { converged = true; break; }
            const double dz = std::clamp(f/(a*(c-u)), -0.5, 0.5);
            bool accepted = false;
            for (int j=0; j<40; ++j) {
                const double candidate = a*std::exp(std::ldexp(dz,-j));
                if (!positive(candidate) || candidate==a) continue;
                const double uc = w-invariant(candidate), cc = speed(candidate);
                const double fc = candidate*uc-q;
                // Check the intermediate area as well as the trial endpoint.
                const double mid = std::sqrt(a)*std::sqrt(candidate);
                const double um = w-invariant(mid), cm = speed(mid);
                if (positive(cm) && std::abs(um)<cm && positive(cc) &&
                    std::abs(uc)<cc && std::isfinite(fc) && std::abs(fc)<std::abs(f)) {
                    a = candidate; accepted = true; break;
                }
            }
            if (!accepted) throw std::runtime_error("port Newton line search failed");
        }
        if (!converged) throw std::runtime_error("port Newton did not converge");
    } else throw std::invalid_argument("unknown port control");
    const double c = speed(a), p = pressure(a), u = q/a;
    const double cw = variance == 0. ? c : wallSpeed(a);
    const double tangent = -rho*cw*cw/(a*(c-u));
    if (!positive(a) || !positive(c) || !positive(cw) || !std::isfinite(p) || !std::isfinite(q) ||
        std::abs(u)>=c || !std::isfinite(tangent))
        throw std::runtime_error("invalid port state");
    return {a,p,q,c,tangent};
}
// Direct local solve for a passive affine terminal pressure response. At fixed
// outgoing characteristic, Q(A)=A*(w-I(A)); solve p(A)-p0-Z*Q(A)=0 in log-area.
// dF/d(log A) = rho*c_wall^2 + Z*A*(c-u_n) > 0 on the subcritical branch.
// Start at the reconstructed interior state; never prescribe pressure AND flow.
template<class Invariant,class Speed,class Pressure>
PortSample solveImpedancePort(End end,double intercept,double impedance,double interiorArea,
    double interiorAxialFlow,double rho,Invariant invariant,Speed wallSpeed,Pressure pressure,
    double variance = 0.) {
    const auto positive=[](double x){return std::isfinite(x)&&x>0.;};
    if(!std::isfinite(intercept)||!std::isfinite(impedance)||impedance<0.||
       !positive(interiorArea)||!positive(rho)||!std::isfinite(interiorAxialFlow)||
       !std::isfinite(variance)||variance<0.)
        throw std::invalid_argument("invalid impedance port input");
    const auto speed=[&](double cw){return variance==0. ? cw : std::sqrt(cw*cw+variance);};
    const double u0=axialSign(end)*interiorAxialFlow/interiorArea,c0=speed(wallSpeed(interiorArea));
    const double w=u0+invariant(interiorArea);
    if(!positive(c0)||!std::isfinite(w)||std::abs(u0)>=c0)
        throw std::runtime_error("impedance interior is not subcritical");
    struct Candidate {double a,u,c,p,q,f,df,stiffness;};
    const auto evaluate=[&](double a) {
        if(!positive(a))throw std::runtime_error("invalid impedance area");
        const double u=w-invariant(a),cw=wallSpeed(a),c=speed(cw),p=pressure(a),q=a*u;
        const double stiffness=rho*cw*cw;
        const double f=p-intercept-impedance*q,df=stiffness+impedance*a*(c-u);
        if(!positive(cw)||!positive(c)||std::abs(u)>=c||!std::isfinite(q)||!std::isfinite(p)||
           !std::isfinite(f)||!positive(df))throw std::runtime_error("invalid impedance state");
        return Candidate{a,u,c,p,q,f,df,stiffness};
    };
    auto a=evaluate(interiorArea);
    for(int iter=0;iter<80;++iter) {
        const double tolerance=1e-8+1e-13*std::max({std::abs(a.p),std::abs(intercept),std::abs(impedance*a.q)});
        if(std::abs(a.f)<=tolerance) {
            const double tangent=-a.stiffness/(a.a*(a.c-a.u));
            if(!std::isfinite(tangent))throw std::runtime_error("invalid impedance tangent");
            return {a.a,a.p,a.q,a.c,tangent};
        }
        const double dz=std::clamp(-a.f/a.df,-.5,.5);
        bool accepted=false;
        for(int ls=0;ls<40;++ls) {
            const double next=a.a*std::exp(std::ldexp(dz,-ls));
            if(next==a.a)continue;
            try {
                // Remain on the connected admissible subcritical branch.
                (void)evaluate(std::sqrt(a.a)*std::sqrt(next));
                const auto b=evaluate(next);
                if(std::abs(b.f)<std::abs(a.f)){a=b;accepted=true;break;}
            } catch(const std::runtime_error&) {}
        }
        if(!accepted) {
            // High distal impedance amplifies the last bit lost in w-I(A).
            // At a representable root recover Q from the affine load instead.
            // Require BOTH pressure and characteristic closure, without relaxing
            // the pressure tolerance or accepting a different subcritical branch.
            if(impedance>0.) {
                const double q=(a.p-intercept)/impedance, u=q/a.a;
                const double roundoff=16*std::numeric_limits<double>::epsilon()*
                    std::max({a.c,std::abs(w),std::abs(invariant(a.a))});
                const double tangent=-a.stiffness/(a.a*(a.c-u));
                if(std::isfinite(q) && std::abs(u)<a.c && std::isfinite(tangent) &&
                   std::isfinite(roundoff) && std::abs(u-a.u)<=roundoff &&
                   std::abs(a.p-intercept-impedance*q)<=tolerance)
                    return {a.a,a.p,q,a.c,tangent};
            }
            throw std::runtime_error("impedance Newton line search failed");
        }
    }
    throw std::runtime_error("impedance Newton iteration limit");
}
// Nonreflecting subcritical boundary relative to a zero-flow reference:
// retain outgoing w=u_n+I(A), set incoming u_n-I(A)=-I(A_ref).
// This is characteristic absorption, not a fixed pressure or arbitrary RCR.
template<class Invariant,class Speed,class Pressure,class AreaFromPressure,class AreaFromInvariant>
PortSample solveAbsorbingPort(End end,double referencePressure,double interiorArea,
    double interiorAxialFlow,double rho,Invariant invariant,Speed speed,Pressure pressure,
    AreaFromPressure inverse,AreaFromInvariant inverseInvariant) {
    if(!std::isfinite(referencePressure)||!std::isfinite(interiorArea)||interiorArea<=0||
       !std::isfinite(interiorAxialFlow)||!std::isfinite(rho)||rho<=0)
        throw std::invalid_argument("invalid absorbing boundary input");
    const double ui=axialSign(end)*interiorAxialFlow/interiorArea,ci=speed(interiorArea);
    if(!std::isfinite(ci)||ci<=0||std::abs(ui)>=ci)throw std::runtime_error("non-subcritical absorbing interior");
    const double ref=inverse(referencePressure);
    if(!std::isfinite(ref)||ref<=0||!std::isfinite(pressure(ref))||
       std::abs(pressure(ref)-referencePressure)>1e-8*std::max(1.,std::abs(referencePressure)))
        throw std::runtime_error("invalid absorbing reference pressure");
    const double w=ui+invariant(interiorArea),iRef=invariant(ref);
    const double u=0.5*(w-iRef),i=0.5*(w+iRef),a=inverseInvariant(i);
    if(!std::isfinite(a)||a<=0||!std::isfinite(u)||!std::isfinite(i)||
       !std::isfinite(invariant(a))||std::abs(invariant(a)-i)>1e-10*std::max(1.,std::abs(i)))
        throw std::runtime_error("invalid absorbing characteristic inversion");
    const double c=speed(a),p=pressure(a),q=a*u;
    if(!std::isfinite(c)||c<=0||std::abs(u)>=c||!std::isfinite(p)||!std::isfinite(q))
        throw std::runtime_error("invalid absorbing face state");
    // Tangent along the fixed outgoing characteristic, not reference-pressure derivative.
    const double z=-rho*c*c/(a*(c-u));
    if(!std::isfinite(z))throw std::runtime_error("invalid absorbing tangent");
    return {a,p,q,c,z};
}
} // namespace eon::cardio1d
