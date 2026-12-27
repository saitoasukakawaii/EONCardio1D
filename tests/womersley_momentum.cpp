#include "VesselPlan.h"
#include "boundaryConditions.h"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace wm = eon::cardio1d::womersley;
constexpr double pi = std::numbers::pi;

static void check(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
static void near(double actual, double expected, double tol, const char* label) {
    if (!(std::abs(actual-expected) <= tol)) {
        std::cerr << label << " actual=" << actual << " expected=" << expected << '\n';
        throw std::runtime_error(label);
    }
}

static YAML::Node tube(int cells, double proximal=0.004, double distal=0.004) {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004}
solver: {momentum_profile: womersley}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.16, h0: 0.0004, E: 600000, Pd: 0, reconstruction: mc}
)");
    auto v=cfg["network"][0];
    v["M"]=cells;
    if (proximal==distal) v["R0"]=proximal;
    else {
        v["Rp"]=proximal;
        v["Rd"]=distal;
    }
    return cfg;
}

static void profileChecks() {
    wm::History steady;
    steady.velocity.fill(-0.6);
    near(steady.variance(),0.12,1.e-15,"Poiseuille momentum");
    near(steady.advanced(-0.6,-0.6,100.).variance(),0.12,1.e-15,"stiff equilibrium");
    near(steady.advanced(-0.6,0.,0.).variance(),0.12,1.e-15,"zero step");

    // Independent radial quadrature of 2*x*Re[(H(x)-1) exp(i*phase)]^2,
    // H=(I0(z)-I0(z*x))/I2(z), z=sqrt(i)*alpha, U=cos(phase).
    struct Reference { double alpha; std::array<double,3> d; };
    constexpr Reference cases[] = {
        {1., {0.3328713158523885,0.00023085131004365402,0.173478684846769}},
        {5., {0.20928699913288976,0.044674717685589733,0.19212640818429713}},
        {15.66, {0.06755836100653399,0.021994559456373436,0.06718163470957014}},
        {40., {0.026506149980259193,0.008806277562070646,0.02648470068671095}}
    };
    double worst=0.;
    for (const auto& sample : cases) {
        const double alpha2=sample.alpha*sample.alpha;
        wm::History h;
        for (std::size_t j=0;j<wm::poles.size();++j) {
            const double r=alpha2/wm::poles[j];
            h.velocity[j]=1./(1.+r*r);
        }
        const int n=8192;
        const double step=2*pi/n;
        for (int k=0;k<=n/4;++k) {
            if (k==0 || k==n/4 || k==n/8) {
                const double exact=sample.d[k==0 ? 0 : k==n/4 ? 1 : 2];
                const double error=std::abs(h.variance()-exact);
                worst=std::max(worst,error);
                check(error<1.1e-7,"harmonic profile including zero crossing");
            }
            h=h.advanced(std::cos(k*step),std::cos((k+1)*step),step/alpha2);
        }
    }
    std::cout << "max harmonic variance error=" << worst << '\n';
}

static void fluxChecks() {
    // Isolate the pure momentum correction. With unsteady friction a
    // nonzero history can drive the fluid even before the first flux.
    auto cfg=tube(4);
    cfg["solver"]["wall_friction"]="quasi_steady";
    VesselPlan plan(cfg);
    Artery& v=*plan.data()[0];
    TimeInfo startup{};
    startup.CFL=0.05;
    near(plan.timeStep(startup,false)/v.getMinDtLocal(),startup.CFL,1.e-14,"quasi-steady startup CFL");
    Workspace work(v.M);
    const double a0=v.A0[0], dt=0.4*v.getMinDtLocal();
    auto& p=*v.womersley;
    // A step in profile energy at zero net flow drives a nonzero flux.
    for (int i=0;i<2;++i) {
        p.history[i].velocity.fill(0.6);
        p.variance[i]=p.history[i].variance();
    }
    v.A0Star=v.AMStar=a0;
    v.Q0Star=v.QMStar=0.;
    v.reconstructCellBoundaryValue(v.Qold,v.Aold,dt,work.reconstruction);
    v.RHS(v.Qold,v.Aold,dt,0,work.euler);
    const double phi=v.arterialPhi(a0,a0,v.beta[0],v.rho);
    const double half=p.history[0].advanced(0.,0.,0.5*dt*pi*v.mu/(v.rho*a0)).variance();
    near(work.euler.fluxQ[0],phi+a0*half,1.e-17,"profile inlet flux");
    near(work.euler.fluxQ[2],phi+a0*half/2,1.e-17,"profile HLL flux");
    near(work.euler.fluxQ[4],phi,1.e-17,"profile outlet flux");
    near(work.euler.RHSQ[1],a0*half/(2.*v.dx),1.e-16,"zero-flow momentum gradient");
    near(p.variance[0],0.12,1.e-15,"predictor did not commit history");

    // Differentiate the production face flux with the history held fixed.
    // The history rows of the homogeneous flux Jacobian vanish identically.
    double worst=0.;
    for (double d : {0.,0.03,0.5}) for (double u : {-0.8,0.,0.6}) {
        const double a=1.12*a0, q=u*a;
        p.left.front()=d;
        auto flux=[&](double area, double flow) {
            v.A0Star=area; v.Q0Star=flow;
            v.RHS(v.Qold,v.Aold,dt,0,work.euler);
            return work.euler.fluxQ.front();
        };
        const double h=a*1.e-5;
        const double fa=(flux(a+h,q)-flux(a-h,q))/(2*h);
        const double fq=(flux(a,q+h)-flux(a,q-h))/(2*h);
        const double c=v.arterialWaveSpeed(a,a0,v.beta[0],v.rho);
        const double b=std::sqrt(c*c+d);
        for (double sign : {-1.,1.}) {
            const double lambda=fq/2.+sign*std::sqrt(fq*fq/4.+fa);
            worst=std::max(worst,std::abs(lambda-(u+sign*b)));
        }
        near(v.checkedProfileSpeed(a,q,a0,v.beta[0],d,dt),b,1.e-13,"HLL wave bound");
        const double derivative=(v.characteristic(a+h,0)-v.characteristic(a-h,0))/(2*h);
        near(a*derivative,b,1.e-8,"invariant derivative");
        near(a*v.characteristicDerivative(a,0),b,1.e-13,"boundary Newton derivative");
        near(v.areaFromProfileInvariant(v.characteristic(a,0),0)/a,1.,1.e-12,"inverse invariant");
    }
    check(worst<1.e-8,"flux Jacobian eigenvalues");
    std::cout << "max eigenvalue error=" << worst << " m/s\n";
    bool rejected=false;
    try { plan.advanceOneStepChecked(1.01*v.getMinDtLocal(),[]{}); }
    catch(const std::domain_error&) { rejected=true; }
    check(rejected,"oversized step accepted");
    rejected=false;
    try { v.checkedProfileSpeed(a0,10.*a0,a0,v.beta[0],0.,dt); }
    catch(const std::domain_error&) { rejected=true; }
    check(rejected,"supercritical state accepted");
    rejected=false;
    try {
        // The old state satisfies the cell bound, the accelerated face does not.
        v.checkedProfileSpeed(a0,a0,v.A0[0],v.beta[0],0.03,0.99*v.getMinDtLocal());
    } catch(const std::domain_error&) { rejected=true; }
    check(rejected,"face CFL violation accepted");
}

// Integrate (U-w) from the change in w, independent of the wall solver's
// affine coefficients, and add the steady drag for the same ramp.
static double meanGradient(const wm::History& old, const wm::History& next,
                           double u0, double u1, double step) {
    double g=2.*(u0+u1);
    for (std::size_t j=0;j<wm::weights.size();++j)
        g+=0.5*wm::weights[j]*(next.velocity[j]-old.velocity[j])/step;
    return g;
}

static void momentumBalance() {
    VesselPlan plan(tube(5));
    auto& v=*plan.data()[0];
    auto& p=*v.womersley;
    Workspace work(v.M);
    const double a=v.A0[0], u=0.12, dt=0.35*v.getMinDtLocal();
    constexpr double energy[]{0.01,0.03,0.05,0.07,0.17};
    for (int i=0;i<v.M;++i) {
        v.Qold[i]=a*u;
        p.history[i].velocity.fill(std::sqrt(3.*energy[i]));
        p.variance[i]=p.history[i].variance();
    }
    // A and Q alone are uniform. The linear D slope must appear in the
    // Hancock step as well as the conservative flux difference.
    v.reconstructCellBoundaryValue(v.Qold,v.Aold,dt,work.reconstruction);
    const double drag=2.*pi*v.mu/v.rho, step=dt*pi*v.mu/(v.rho*a);
    const double umid=v.cellQl_hat[2]/a;
    const auto mid=p.history[2].advanced(u,umid,0.5*step);
    const double shear=meanGradient(p.history[2],mid,u,umid,0.5*step);
    const double qmid=a*u+0.5*dt*(-drag*shear-a*0.02/v.dx);
    near(v.cellQl_hat[2],qmid,1.e-18,"profile gradient in predictor");
    near(v.cellQr_hat[2],qmid,1.e-18,"profile predictor at right face");

    // Use unequal states and different history on either side of one face.
    const int face=4;
    const double al=1.02*a, ar=0.98*a, ul=-0.24, ur=0.15;
    const double ql=al*ul, qr=ar*ur;
    v.cellAr_hat[face-1]=al; v.cellAl_hat[face]=ar;
    v.cellQr_hat[face-1]=ql; v.cellQl_hat[face]=qr;
    v.A0Star=1.015*a; v.AMStar=0.99*a;
    v.Q0Star=0.15*a; v.QMStar=-0.05*a;
    const double dl=p.right[face-1], dr=p.left[face];
    check(std::abs(dl-dr)>0.01,"distinct interface histories");
    auto c2=[&](double area) { return v.beta[0]*std::sqrt(area/a)/(2.*v.rho); };
    auto flux=[&](double area,double q,double d) {
        return area*(std::pow(q/area,2)+d+(2./3.)*c2(area));
    };
    const double cl=std::sqrt(c2(al)+dl), cr=std::sqrt(c2(ar)+dr);
    const double sm=std::min(ul-cl,ur-cr), sp=std::max(ul+cl,ur+cr);
    const double expected=(sp*flux(al,ql,dl)-sm*flux(ar,qr,dr)+sm*sp*(qr-ql))/(sp-sm);
    const double inlet=flux(v.A0Star,v.Q0Star,p.left.front());
    const double outlet=flux(v.AMStar,v.QMStar,p.right.back());
    const auto old=p.history;
    v.solverEuler(dt,work.euler);
    double source=0.;
    for (int i=0;i<v.M;++i) {
        const auto predicted=old[i].advanced(u,v.U[i],step);
        for (std::size_t j=0;j<wm::poles.size();++j)
            near(p.history[i].velocity[j],predicted.velocity[j],2.e-14,"single history commit");
        source-=v.dx*drag*meanGradient(old[i],predicted,u,v.U[i],step);
    }
    near(work.euler.fluxQ.front(),inlet,1.e-17,"upstream profile flux");
    near(work.euler.fluxQ[face],expected,1.e-17,"unequal HLL profile states");
    near(work.euler.fluxQ.back(),outlet,1.e-17,"downstream profile flux");
    const double change=v.dx*(std::accumulate(v.Qold.begin(),v.Qold.end(),0.)-v.M*a*u);
    const double balance=change-dt*(inlet-outlet+source);
    near(balance,0.,1.e-18,"integrated momentum balance");
    std::cout << "momentum balance residual=" << balance << " m^4/s\n";
}

static void equilibriumChecks() {
    VesselPlan plan(tube(16,0.005,0.003));
    auto& v=*plan.data()[0];
    v.RT=0.;
    for (int n=0;n<100;++n) {
        const double dt=0.75*v.getMinDtLocal();
        plan.advanceOneStepSerial(dt,[&] {
            solveInletU(v,0.,dt,0.,1);
            solveOutletReflection(v,dt,2);
        });
    }
    for (int i=0;i<v.M;++i) {
        near(v.Aold[i]/v.A0[i],1.,1.e-12,"taper rest area");
        near(v.U[i],0.,1.e-12,"taper rest velocity");
        near(v.womersley->variance[i],0.,1.e-24,"taper rest memory");
    }
    auto small=tube(1,0.0001,0.0001);
    small["network"][0]["h0"]=0.00001;
    VesselPlan narrow(small);
    auto& a=*narrow.data()[0];
    near(a.getMinDtLocal()*(8.*pi*a.mu/a.rho)/a.Aold[0],1.,1.e-12,"wall damping limit");
}

using Trace=std::array<double,32>;
static double difference(const Trace& a,const Trace& b) {
    double e=0.;
    for (std::size_t k=0;k<a.size();++k) e=std::max(e,std::abs(a[k]-b[k]));
    return e;
}

struct Pulse { Trace velocity{}, shear{}; };
static Pulse reversingPulse(int cells,double cfl) {
    VesselPlan plan(tube(cells));
    auto& v=*plan.data()[0];
    v.RT=0.;
    const auto volume=[&] {
        return std::accumulate(v.Aold.begin(),v.Aold.end(),0.)*v.dx;
    };
    const double initial=volume(), period=0.32;
    double t=0., integral=0., drift=0., minArea=1., maxCourant=0.;
    int reversals=0;
    Pulse trace{},previous{};
    for (int cycle=0;cycle<9;++cycle) {
        previous=trace;
        for (std::size_t j=0;j<trace.velocity.size();++j) {
            const double target=(cycle+(j+1.)/trace.velocity.size())*period;
            while (t<target) {
                const double step=std::min(cfl*v.getMinDtLocal(),target-t);
                const double phase=2.*pi*(t+0.5*step)/period;
                const double u=0.04+0.3*std::sin(phase)+0.12*std::sin(2.*phase);
                const double oldFlow=v.Qold[cells/2];
                plan.advanceOneStepSerial(step,[&] {
                    solveInletU(v,u,step,t,1);
                    solveOutletReflection(v,step,2);
                    near(v.QMStar/v.AMStar,v.characteristic(v.AMStar,cells),2.e-12,"reflection");
                });
                if (oldFlow*v.Qold[cells/2]<0.) {
                    ++reversals;
                    check(v.womersley->variance[cells/2]>0.,"missing memory through reversal");
                }
                integral+=step*(v.Q0Star-v.QMStar);
                drift=std::max(drift,std::abs(volume()-initial-integral)/initial);
                double speed=0.;
                for (int i=0;i<cells;++i) {
                    minArea=std::min(minArea,v.Aold[i]/v.A0[i]);
                    const double d=v.womersley->history[i].variance();
                    const double wave=std::sqrt(v.c[i]*v.c[i]+d);
                    speed=std::max(speed,std::abs(v.Qold[i]/v.Aold[i])+wave);
                }
                near(v.getMinDtLocal()*speed/v.dx,1.,1.e-12,"CFL with updated history");
                maxCourant=std::max(maxCourant,step*speed/v.dx);
                t+=step;
            }
            // Boundary star values are at the last substep midpoint, which
            // varies with dt. Compare cell states at exactly the sample time.
            trace.velocity[j]=0.5*(v.U[cells/2-1]+v.U[cells/2]);
            trace.shear[j]=0.5*(v.wallShearAt(cells/2-1)+v.wallShearAt(cells/2));
            check(std::isfinite(trace.shear[j]),"non-finite WSS");
        }
    }
    const double periodic=difference(trace.velocity,previous.velocity);
    const double shearPeriodic=difference(trace.shear,previous.shear);
    std::cout << "M=" << cells << " CFL=" << cfl << " peak Courant=" << maxCourant
              << " min A/A0=" << minArea << " volume drift=" << drift
              << " reversals=" << reversals << " periodic error=" << periodic
              << " WSS periodic error (Pa)=" << shearPeriodic << '\n';
    check(reversals>=16 && minArea>0.7 && maxCourant<1.,"pulse stability");
    check(drift<2.e-12,"mass conservation");
    check(periodic<1.e-5 && shearPeriodic<1.e-4,"periodic settling");
    return trace;
}

int main() try {
    profileChecks();
    fluxChecks();
    momentumBalance();
    equilibriumChecks();
    const auto coarse=reversingPulse(10,0.5), medium=reversingPulse(20,0.5);
    const auto fine=reversingPulse(40,0.5), fast=reversingPulse(40,0.85);
    const double e1=difference(coarse.velocity,medium.velocity), e2=difference(medium.velocity,fine.velocity);
    const double w1=difference(coarse.shear,medium.shear), w2=difference(medium.shear,fine.shear);
    std::cout << "mesh differences=" << e1 << ", " << e2
              << " CFL sensitivity=" << difference(fine.velocity,fast.velocity) << " m/s\n"
              << "WSS mesh differences=" << w1 << ", " << w2
              << " CFL sensitivity=" << difference(fine.shear,fast.shear) << " Pa\n";
    check(e2<0.7*e1 && e2<0.005,"grid refinement");
    check(difference(fine.velocity,fast.velocity)<0.002,"time step sensitivity");
    check(w2<0.7*w1 && w2<0.05,"WSS grid refinement");
    check(difference(fine.shear,fast.shear)<0.02,"WSS time step sensitivity");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
