#include "DissectionEnergy.hpp"

#include <cmath>
#include <numbers>
#include <ostream>
#include <stdexcept>

namespace eon::cardio1d::dissection {
namespace {
Pair pressure(const Material& m, const State& v, int lanes) {
    if (lanes==2) return response(m,v.a).p;
    const double q=(v.a[0]-m.a0[0])/m.a0[0];
    return {m.reference[0]+m.beta[0]*q/(1.+std::sqrt(v.a[0]/m.a0[0])),0.};
}

// Integral over 0 <= t <= 1 of (U-w)^2, with U affine and w' = x*(U-w).
// U-w = lag*exp(-xt) + du*(1-exp(-xt))/x. Use the small-x series for
// the last square to avoid losing all significant digits at small steps.
double lagSquare(double x, double lag, double du) {
    const double decay=-std::expm1(-x);
    const double j=decay/x;
    const double a=j*(1.-.5*decay);
    const double c=x<.025 ?
        1./3.+x*(-.25+x*(7./60.+x*(-1./24.+x*(31./2520.+x*(-1./320.+x*127./181440.))))) :
        ((1.-2.*j+a)/x)/x;
    return a*lag*lag+j*j*lag*du+c*du*du;
}
} // namespace

void detail::stageEnergy(EnergyBudget& e, const Segment& seg, std::span<const State> u,
                         const Rates& rates, int lanes, double weight) {
    e.work+=weight*rates.boundaryPower;
    // The unsteady law has zero segment drag. Its modal dissipation is
    // integrated separately over the accepted ramp.
    for (std::size_t j=0; j<u.size(); ++j) {
        for (int i=0; i<lanes; ++i) {
            const double v=u[j].q[i]/u[j].a[i];
            e.friction+=weight*seg.grid.dx(j)*seg.rho*seg.dragAt(j,i)*v*v;
        }
    }
    for (std::size_t k=0; k<seg.tears.size(); ++k) {
        const auto j=seg.tears[k].cell;
        const auto p=pressure(seg.material[j],u[j],lanes);
        const double flow=rates.transfer[k];
        const double dv=u[j].q[0]/u[j].a[0]-u[j].q[1]/u[j].a[1];
        e.cellHydraulic+=weight*flow*(p[0]-p[1]);
        // Transfer carries the donor's axial velocity, losing kinetic
        // energy as it mixes with the receiver in either direction.
        e.mixing+=weight*.5*seg.rho*std::abs(flow)*dv*dv;
    }
}

void detail::storageEnergy(EnergyBudget& e, const Segment& seg, std::span<const State> before,
                           std::span<const State> after, int lanes) {
    for (std::size_t j=0; j<before.size(); ++j) {
        const auto& m=seg.material[j];
        const double dx=seg.grid.dx(j);
        const auto& a=before[j];
        const auto& b=after[j];
        const auto p=pressure(m,a,lanes), r=pressure(m,b,lanes);
        const double gap0=p[0]-p[1], gap1=r[0]-r[1];
        const double shift=lanes==2 ? m.compliance*(gap1-gap0) : 0.;
        e.flap+=dx*.5*(gap0+gap1)*shift;
        for (int i=0; i<lanes; ++i) {
            const double u=a.q[i]/a.a[i], v=b.q[i]/b.a[i];
            const double da=b.a[i]-a.a[i], dq=b.q[i]-a.q[i];
            e.kinetic+=.5*seg.rho*dx*((v+u)*dq-u*v*da);
            // Integral of p dB, B the independent free-wall area.
            const double db=da-(i==0 ? shift : -shift);
            double energy=.5*(r[i]+p[i])*db;
            if (m.wall==Wall::squareRoot) {
                const double dp=r[i]-p[i], z=dp/m.beta[i];
                energy+=m.a0[i]*dp*z*z/6.;
            }
            e.freeWall+=dx*energy;
        }
    }
}

void ZielkeFriction::addEnergy(EnergyBudget& e, const Segment& seg, std::span<const State> old,
                               std::span<const State> trial, double dt, const ZielkeFriction& next) const {
    if (this==&next || old.size()!=trial.size() || !(dt>0.) || !std::isfinite(dt)
        || lanes_!=next.lanes_ || rho_!=next.rho_ || mu_!=next.mu_ || spectra_!=next.spectra_
        || history_.size()!=next.history_.size())
        throw std::invalid_argument("invalid Zielke energy history");
    stepLimit(seg,old,lanes_);
    for (std::size_t j=0; j<old.size(); ++j) {
        const double factor=2.*std::numbers::pi*mu_*seg.grid.dx(j);
        for (int i=0; i<lanes_; ++i) {
            const std::size_t index=j*lanes_+i;
            const auto& input=wall(index);
            const auto& start=history_[index].velocity;
            const auto& end=next.history_[index].velocity;
            const double u=old[j].q[i]/old[j].a[i], v=trial[j].q[i]/trial[j].a[i];
            const double rate=std::numbers::pi*(mu_/rho_)/seg.material[j].a0[i];
            double stored=0., loss=input.steady()*(u*u+u*v+v*v)/3.;
            for (std::size_t k=0; k<input.size(); ++k) {
                const double lambda=input.rate(k)*rate, gain=input.gain(k);
                stored+=.5*(gain/lambda)*(end[k]-start[k])*(end[k]+start[k]);
                loss+=gain*lagSquare(dt*lambda,u-start[k],v-u);
            }
            e.memory+=factor*stored;
            e.friction+=factor*dt*loss;
        }
    }
}

void detail::validateEnergy(const EnergyBudget& e) {
    if (!std::isfinite(e.remainder()) || e.friction<0. || e.cellHydraulic<0. || e.mixing<0. ||
        e.branch<0. || e.nodeHydraulic<0.)
        throw std::runtime_error("dissection: nonfinite energy or negative modeled dissipation");
}

void detail::writeEnergy(std::ostream& out, std::uint64_t step, double time, double dt,
                         const EnergyBudget& e) {
    out << step << ',' << time << ',' << dt << ',' << e.work << ',' << e.kinetic << ','
        << e.freeWall << ',' << e.flap << ',' << e.memory << ',' << e.opening << ','
        << e.friction << ',' << e.cellHydraulic << ',' << e.mixing << ',' << e.branch << ','
        << e.nodeHydraulic << ',' << e.openingQuadrature << ',' << e.remainder() << '\n';
}

} // namespace eon::cardio1d::dissection
