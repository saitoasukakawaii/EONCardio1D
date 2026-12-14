#pragma once
#include <cmath>
#include <stdexcept>
// Independent elastic reference to Mynard 2012 Eq.16–17 and 2015 T3–T4.
// SI units. Does not implement viscosity or replace a native law.
namespace litval {
struct MynardPowerLaw {
    double rho,A0,c0,P0,Pcollapse,Pext;
    double b() const {
        if(!(std::isfinite(rho)&&rho>0&&std::isfinite(A0)&&A0>0&&std::isfinite(c0)&&c0>0&&
             std::isfinite(P0)&&std::isfinite(Pcollapse)&&P0>Pcollapse&&std::isfinite(Pext)))
            throw std::invalid_argument("invalid Mynard parameters");
        const double beta=2*rho*c0*c0/(P0-Pcollapse);
        if(!(std::isfinite(beta)&&beta>0))throw std::invalid_argument("invalid exponent");
        return beta;
    }
    double logratio(double A) const {
        if(!std::isfinite(A)||A<=0)throw std::domain_error("nonpositive area");
        return std::log(A/A0);
    }
    double pressure(double A) const {return Pext+P0+(P0-Pcollapse)*std::expm1(.5*b()*logratio(A));}
    double area(double p) const {
        const double beta=b(),r=(p-Pext-P0)/(P0-Pcollapse);
        if(!std::isfinite(p)||r<=-1)throw std::domain_error("at/below collapse pressure");
        const double A=A0*std::exp(2/beta*std::log1p(r));
        if(!std::isfinite(A)||A<=0)throw std::domain_error("unrepresentable area");
        return A;
    }
    double speed(double A) const {return c0*std::exp(.25*b()*logratio(A));}
    double derivative(double A) const {const double c=speed(A);return rho*c*c/A;}
    double invariant(double A) const {const double beta=b();return 4*c0/beta*std::expm1(.25*beta*logratio(A));}
    double potential(double A) const {const double n=1+.5*b();return A0*c0*c0/n*std::expm1(n*logratio(A));}
};
}
