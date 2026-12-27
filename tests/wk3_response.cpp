#include "VesselPlan.h"
#include "boundaryConditions.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
// Xiao, Alastruey & Figueroa, doi:10.1002/cnm.2598, Eq. (12) and Table II.
// Use their aortic RCR, tube dimensions, stiffness, Pd and mean flow in SI.
// The waveform and the nonzero downstream pressure are synthetic.
constexpr double r1 = 1.1752e7, r2 = 1.1167e8, compliance = 1.0163e-8;
constexpr double pd = 9500., pout = 900., meanFlow = 6.17e-3/60.;
constexpr double period = 1., omega = 2.*std::numbers::pi/period;
constexpr double radius = .012, thickness = .0012, young = 4.e5;
constexpr double rho = 1060., sigma = .5;
constexpr double a0 = std::numbers::pi*radius*radius;
constexpr double beta = young*thickness/((1.-sigma*sigma)*radius);

// With Pc = P - R1 Q, Eq. (12) becomes tau Pc' + Pc = Pout + R2 Q.
// Q = meanFlow*(1 - cos(wt) + sin(wt)). Match both harmonics, then
// add the homogeneous response so Pc(0) = Pinit = Pd and Q(0) = 0.
double capacitor(double t) {
    constexpr double tau = r2*compliance, b = omega*tau;
    constexpr double sine = (1.-b)/(1.+b*b), cosine = -(1.+b)/(1.+b*b);
    constexpr double transient = pd-pout-r2*meanFlow*(1.+cosine);
    return pout + r2*meanFlow*(1.+sine*std::sin(omega*t)+cosine*std::cos(omega*t))
           + transient*std::exp(-t/tau);
}

struct Errors {
    double pc = 0., pressure = 0., flow = 0., volume = 0.;
};

YAML::Node aorticTube() {
    auto cfg = YAML::Load(R"(
blood: {}
solver: {}
network:
  - {label: aorta, sn: 1, tn: 2, L: 0.24137, M: 4, outletType: wk3}
)");
    cfg["blood"]["rho"] = rho;
    cfg["blood"]["sigma"] = sigma;
    auto node = cfg["network"][0];
    node["R0"] = radius;
    node["E"] = young;
    node["h0"] = thickness;
    node["Pd"] = pd;
    node["Pinit"] = pd;
    node["Pout"] = pout;
    node["R1"] = r1;
    node["R2"] = r2;
    node["Cc"] = compliance;
    return cfg;
}

void referenceSpeedLaw() {
    for (const auto* type:{"linear","exponential"}) {
        auto cfg=aorticTube();
        auto node=cfg["network"][0];
        node.remove("E");
        node.remove("h0");
        node.remove("R0");
        node["radiusType"]=type;
        node["Rp"]=.0152;
        node["Rd"]=.0099;
        node["M"]=17;
        node["Pinit"]=0.;
        node["reference_wave_speed"]=YAML::Load("{speed: 13.3, radius: 0.0005, exponent: 0.3}");
        VesselPlan plan(cfg);
        auto& v=*plan.data()[0];
        const bool linear=std::string(type)=="linear";
        auto radius=[&](double x) {
            const double f=x/v.Length;
            return linear ? v.Rp*(1.-f)+v.Rd*f : v.Rp*std::pow(v.Rd/v.Rp,f);
        };
        auto speed=[&](double x) { return 13.3/std::pow(2000.*radius(x),.3); };
        auto stiffness=[&](double x) { return 2.*rho*speed(x)*speed(x); };
        auto check=[&](double x,double area,double beta,double derivative) {
            const double h=v.Length*1.e-5;
            const double slope=(stiffness(x+h)-stiffness(x-h))/(2.*h);
            if (std::abs(v.getWaveSpeed(area,area,beta,rho)-speed(x))>1.e-11 ||
                std::abs(derivative/slope-1.)>1.e-8 || !v.wellBalancedArtery)
                throw std::runtime_error("Xiao reference speed or spatial gradient mismatch");
        };
        for (int i=0;i<v.M;++i) {
            check(v.x0[i],v.A0[i],v.beta[i],v.dbetadx[i]);
            const double ratio=1.-pd/stiffness(v.x0[i]);
            if (std::abs(v.Aold[i]/v.A0[i]-ratio*ratio)>1.e-12)
                throw std::runtime_error("zero-pressure area disagrees with Xiao Eq. (9)");
        }
        for (int i=0;i<=v.M;++i)
            check(v.xInterface[i],v.A0Interface[i],v.betaInterface[i],v.dbetadxInterface[i]);
    }
}

void initialPressure() {
    auto cfg = aorticTube();
    auto node = cfg["network"][0];
    node["PcInit"] = 7200.;
    VesselPlan explicitLoad(cfg);
    auto& v = *explicitLoad.data()[0];
    v.initialWK3(node);
    if (v.Pc != 7200. || std::abs(v.P.back()-pd) > 1.e-9)
        throw std::runtime_error("PcInit must override only the WK3 capacitor pressure");
    node.remove("PcInit");
    node.remove("Pinit");
    VesselPlan legacy(cfg);
    auto& old = *legacy.data()[0];
    old.initialWK3(node);
    if (old.Pc != 0. || std::abs(old.P.back()-pd) > 1.e-9)
        throw std::runtime_error("legacy arterial startup changed without Pinit");
}

void limitingResistance() {
    // A pressure residual alone cannot detect Q lost when R is tiny.
    // Conversely, for very large R one ulp of velocity can corrupt R*Q.
    for (bool profile : {false, true}) {
        auto cfg = aorticTube();
        if (profile) cfg["solver"]["momentum_profile"] = "womersley";
        VesselPlan plan(cfg);
        auto& v = *plan.data()[0];
        v.initialWK3(cfg["network"][0]);
        if (profile) v.womersley->right.back() = .25;
        const int m = v.M;
        const double a = v.A0Interface[m];
        v.cellAr_hat.back() = a;
        for (double u : {-.1, .1}) for (double r : {1.e-3, 1., 1.e3, 1.e8, 1.e12, 1.e15, 1.e18}) {
            v.cellQr_hat.back() = a*u;
            for (bool wk : {false,true}) {
                v.Pc = v.Pout = pd;
                v.R1 = v.R_TOT = r;
                if (wk) solveOutletWK3(v,1.e-4,2);
                else solveOutletResistance(v,1.e-4,2);
                const double du = v.QMStar/v.AMStar+v.characteristic(v.AMStar,m)-v.characteristic(a,m)-u;
                const double dp = beta*(std::sqrt(v.AMStar/a)-1.)-r*v.QMStar;
                if (!(std::abs(du)<1.e-12 && std::abs(dp)<2.e-8 && v.QMStar*u>0.))
                    throw std::runtime_error("resistive boundary lost the pressure or characteristic equation");
            }
        }
    }
}

void stiffRelaxation() {
    auto cfg = aorticTube();
    auto node = cfg["network"][0];
    node["Pout"] = pd;
    node["PcInit"] = pd+1.;
    node["R1"] = 1.e7;
    node["R2"] = 1.e8;
    node["Cc"] = 1.e-13;
    VesselPlan plan(cfg);
    auto& v = *plan.data()[0];
    v.initialWK3(node);
    v.cellAr_hat.back() = v.A0Interface.back();
    v.cellQr_hat.back() = 0.;
    v.AMStar = a0;
    v.QMStar = 0.;
    const auto reject = [&](double dt) {
        const double pc = v.Pc, a = v.AMStar, q = v.QMStar;
        bool rejected = false;
        try { solveOutletWK3(v,dt,2); }
        catch (const std::runtime_error&) { rejected = true; }
        if (!rejected || v.Pc!=pc || v.AMStar!=a || v.QMStar!=q)
            throw std::runtime_error("failed WK3 solve changed the boundary state");
    };
    // The tube admittance also matters, even when dt/(R2 C) is only 1.
    reject(1.e-5);
    reject(1.e-4);
    node["wk3_integration"] = "exponential_mean";
    for (double rp : {0., 1.e7}) for (double x : {1.e-8, 1., 10., 1.e6}) {
        node["R1"] = rp;
        v.initialWK3(node);
        const double dt = x*v.R2*v.Cc;
        // Linearization about the resting tube gives an independent
        // decay factor. At rp=0, x=1 it is -0.4553, not exp(-1).
        const double z = rho*std::sqrt(beta/(2.*rho))/a0;
        const double lag = -std::expm1(-x)/x;
        const double factor = std::exp(-x)-x*lag*lag/((z+rp)/v.R2+1.-lag);
        for (int step=0; step<20; ++step) {
            const double old = v.Pc-pd;
            solveOutletWK3(v,dt,2);
            const double next = old*std::exp(-x)-v.R2*v.QMStar*std::expm1(-x);
            const double mean = beta*(std::sqrt(v.AMStar/a0)-1.)-rp*v.QMStar;
            const double balance = dt*(v.QMStar-mean/v.R2)-v.Cc*(v.Pc-pd-old);
            if (!(std::abs(v.Pc-pd-next) < 5.e-12 &&
                  std::abs(v.Pc-pd-factor*old) < 1.e-4*old*old+4.e-8 &&
                  std::abs(v.Pc-pd) <= std::abs(old)+2.e-8 &&
                  std::abs(balance) < 1.e-22+dt*2.e-8/v.R2))
                throw std::runtime_error("stiff WK3 release or mean distal flux incorrect");
        }
        if (x>=1. && !(std::abs(v.Pc-pd)<1.e-6))
            throw std::runtime_error("stiff WK3 pressure did not relax to the reservoir");
    }
    v.cellQr_hat.back() = 100.*a0;
    reject(1.e-4);
    v.cellQr_hat.back() = 0.;
    v.Pc = 1.e12;
    reject(1.e-6);
}

Errors response(int stepsPerPeriod, bool mean) {
    auto cfg = aorticTube();
    if (mean) cfg["network"][0]["wk3_integration"] = "exponential_mean";
    VesselPlan plan(cfg);
    auto& v = *plan.data()[0];
    v.initialWK3(cfg["network"][0]);
    if (!(std::abs(v.Pc-pd) < 1.e-9))
        throw std::runtime_error("WK3 must start at the explicit resting arterial pressure");

    const double dt = period/stepsPerPeriod;
    const double c0 = std::sqrt(beta/(2.*rho));
    Errors error;
    double netVolume = 0.;
    for (int n=0; n<2*stepsPerPeriod; ++n) {
        const double t = (n+(mean ? .5 : 0.))*dt;
        const double q = meanFlow*(1.-std::cos(omega*t)+std::sin(omega*t));
        const double p = capacitor(t)+r1*q;
        const double ratio = 1.+(p-pd)/beta;
        // Supply only the incident characteristic U+4c at the right face.
        // Use A0 for the interior predictor so the boundary solver has to
        // recover its own star area and flow, without any numerical Pc input.
        const double incoming = q/(a0*ratio*ratio) + 4.*c0*(std::sqrt(ratio)-1.);
        v.cellAr_hat.back() = a0;
        v.cellQr_hat.back() = a0*incoming;
        const double oldPc = v.Pc;
        solveOutletWK3(v,dt,2);

        // The face uses either Pc_n or a step average. In both cases
        // the capacitor itself has already advanced to n+1.
        const double actualRatio = std::sqrt(v.AMStar/a0);
        const double actualP = pd+beta*(actualRatio-1.);
        const double recovered = v.QMStar/v.AMStar + 4.*c0*(std::sqrt(actualRatio)-1.);
        const double facePc = actualP-r1*v.QMStar;
        const double equilibrium = pout+r2*v.QMStar;
        const double x = dt/(r2*compliance);
        const double expectedPc = mean ? equilibrium+(oldPc-equilibrium)*(-std::expm1(-x)/x) : oldPc;
        if (!(std::abs(recovered-incoming) < 1.e-9 &&
              std::abs(facePc-expectedPc) < 1.e-7 && std::isfinite(v.Pc)))
            throw std::runtime_error("inconsistent WK3 characteristic or proximal pressure drop");
        netVolume += dt*(v.QMStar-((mean ? facePc : oldPc)-pout)/r2);
        error.volume = std::max(error.volume,std::abs(compliance*(v.Pc-pd)-netVolume));
        error.pc = std::max(error.pc,std::abs(v.Pc-capacitor((n+1)*dt)));
        error.pressure = std::max(error.pressure,std::abs(actualP-p));
        error.flow = std::max(error.flow,std::abs(v.QMStar-q));
    }
    std::cout << std::setprecision(8) << (mean ? "exponential_mean" : "explicit_euler")
              << " steps/period=" << stepsPerPeriod
              << " max_abs_Pc_Pa=" << error.pc << " max_abs_P_Pa=" << error.pressure
              << " max_abs_Q_m3_s=" << error.flow << " max_volume_residual_m3=" << error.volume << '\n';
    if (!(error.volume < 1.e-16))
        throw std::runtime_error("WK3 cumulative volume imbalance");
    return error;
}
} // namespace

void convergence(bool mean) {
    auto coarse = response(64,mean);
    const double limit = mean ? .28 : .55;
    for (int steps : {128,256,512,1024}) {
        const auto fine = response(steps,mean);
        if (!(fine.pc < limit*coarse.pc && fine.pressure < limit*coarse.pressure &&
              fine.flow < limit*coarse.flow))
            throw std::runtime_error("WK3 response failed time refinement");
        coarse = fine;
    }
    const double factor = mean ? .005 : 1.;
    if (!(coarse.pc < 10.*factor && coarse.pressure < 10.*factor && coarse.flow < .005*meanFlow*factor))
        throw std::runtime_error("WK3 finest-grid response outside tolerance");
}

int main() try {
    referenceSpeedLaw();
    initialPressure();
    limitingResistance();
    stiffRelaxation();
    convergence(false);
    convergence(true);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
