#pragma once
#include "Kroon.hpp"
#include <numbers>

namespace eon::cardio1d::kroon::detail {

struct EndState {
    const Section& wall;
    Geometry geometry;
    double q, dqdt;
};

struct MomentumRow {
    double residual, pL, pR, qL, qR;
};

// Trapezoidal integration of Eq. 2 with the full new-time-level Eq. 3.
// dp = p_R - p_L. k0 is the coefficient of q^{n+1} in dqdt. Differentiate
// both the convective flux jump and its two 1/A prefactors.
inline MomentumRow momentumRow(const Parameters& m, double half, double k0, double dp,
                               EndState l, EndState r) {
    const auto drag=[&](EndState v) {
        const double a=v.geometry.area;
        return 4.*std::numbers::pi_v<double>*m.viscosity/(v.wall.boundaryFraction()*a*a);
    };
    const double scale=1.-.25*(l.wall.boundaryFraction()+r.wall.boundaryFraction());
    const double il=m.rho/l.geometry.area, ir=m.rho/r.geometry.area, avg=.5*(il+ir);
    const double kl=drag(l), kr=drag(r);
    const double fl=l.wall.momentumFactor()*l.q/l.geometry.area;
    const double fr=r.wall.momentumFactor()*r.q/r.geometry.area;
    const double jump=fr*r.q-fl*l.q;
    const double bl=l.geometry.compliance/l.geometry.area;
    const double br=r.geometry.compliance/r.geometry.area;
    return {
        scale*dp + half*(il*l.dqdt+kl*l.q+ir*r.dqdt+kr*r.q) + avg*jump,
        -scale-bl*(half*(il*l.dqdt+2.*kl*l.q)+.5*il*jump-avg*fl*l.q),
         scale-br*(half*(ir*r.dqdt+2.*kr*r.q)+.5*ir*jump+avg*fr*r.q),
        half*(il*k0+kl)-2.*avg*fl,
        half*(ir*k0+kr)+2.*avg*fr
    };
}

} // namespace eon::cardio1d::kroon::detail
