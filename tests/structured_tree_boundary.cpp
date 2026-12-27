#include "VesselPlan.h"
#include "ArteryNode.h"
#include "eoncardio1d/StructuredTree.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <numbers>

namespace {
using namespace eon::cardio1d::micro;
constexpr double radius = .0026485, rho = 1060., mu = .004;
constexpr double pScale = 1.e4/(rho*981.); // Pa to nondimensional
constexpr double qScale = 1.e-5; // volume rate unit, m^3/s
constexpr double period = .89;

YAML::Node configuration() {
    return YAML::Load(R"(
blood: {rho: 1060., mu: .004, sigma: .5}
solver: {}
network:
  - {label: carotid, sn: 1, tn: 2, L: .126, M: 4, R0: .0026485, E: 700000.,
     h0: .00024, Pd: 8200., outletType: st, Pout: 380.}
)");
}

void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

// Prescribe a nonperiodic pressure, derive Q by direct convolution in SI,
// and supply only u+4c to the terminal. No FFT or ring indices in the oracle.
void transient(int n, bool partitioned=false) {
    VesselPlan plan(configuration());
    auto& v = *plan.data()[0];
    v.Pout = 380.;
    v.Pext.back() = 120.;
    v.tree = std::make_unique<Artery::StructureTreeState>();
    v.tree->pL.assign(n, 0.);
    TimeInfo clock{};
    clock.Period = period;
    clock.tmstps = n;
    clock.dt = period/n;
    std::vector<double> kernel, pressure;
    for (int m=0; m<n; ++m) {
        double tap = m==0 ? 5.e-9 : 2.1e-9*std::pow(-.67,m-1);
        // Keep a nonnegligible tail at every FFT band and the final lag.
        if (m>=128) tap = m==n-1 ? -1.25e-9 : 8.e-10*std::sin(.92*m)/std::sqrt(m);
        kernel.push_back(tap);
        v.tree->yy.push_back(kernel.back()/(10.*clock.dt*qScale*pScale));
    }
#ifdef TEST_LEGACY_SST
    if (partitioned) v.tree->tail = eon::cardio1d::legacy::makeTreeHistory(v.tree->yy);
#endif
    constexpr double a0 = std::numbers::pi*radius*radius;
    constexpr double beta = 700000.*.00024/(.75*radius);
    const double c0 = std::sqrt(beta/(2.*rho));
    double dq = 0., dp = 0., du = 0.;
    bool reverse = false;
    for (int k=0; k<4*n+5; ++k) {
        clock.step = k+1;
        pressure.push_back(95.+780.*std::cos(.61*k)-210.*std::sin(.33*k));
        double q = 0.;
        for (int m=0; m<n && m<=k; ++m) q += kernel[m]*pressure[k-m];
        reverse |= (q<0.);
        const double ratio = 1.+(pressure[k]+380.)/beta;
        const double input = q/(a0*ratio*ratio) + 4.*c0*(std::sqrt(ratio)-1.);
        v.cellAr_hat.back() = a0;
        if (partitioned && k==127) {
            // A rejected trial on the first band boundary must not advance
            // its FFT, even when the same physical time step is retried.
            v.cellQr_hat.back() = a0*100.;
            bool failed=false;
            try { solveOutletSST(v,clock,2); } catch (const std::runtime_error&) { failed=true; }
            check(failed && v.tree->completed==127,"rejected block advanced");
        }
        v.cellQr_hat.back() = a0*input;
        solveOutletSST(v,clock,2);
        const double actual = std::sqrt(v.AMStar/a0);
        const double recovered = v.QMStar/v.AMStar + 4.*c0*(std::sqrt(actual)-1.);
        const double p = v.tree->pL[clock.stSlot()]/pScale;
        check(std::isfinite(recovered) && std::isfinite(p), "nonfinite outlet");
        dp = std::max({dp,std::abs(p-pressure[k]),std::abs(beta*(actual-1.)-380.-p)});
        dq = std::max(dq,std::abs(v.QMStar-q));
        du = std::max(du,std::abs(recovered-input));
    }
    std::cout << "transient " << n << " dP_Pa " << dp << " dQ_m3_s " << dq << " dW_m_s " << du << '\n';
    check(reverse && dp<5.e-8 && dq<2.e-16 && du<1.e-12,"manufactured history mismatch");

    const auto previous = v.tree->pL;
    const double a = v.AMStar, q = v.QMStar;
    auto rejected = [&] {
        try { solveOutletSST(v,clock,2); }
        catch (const std::exception& e) {
            check(previous==v.tree->pL && a==v.AMStar && q==v.QMStar &&
                  std::string(e.what()).find("node 2")!=std::string::npos,"failed trial leaked");
            return;
        }
        throw std::runtime_error("accepted invalid SST state");
    };
    clock.step = 0;
    rejected();
    clock.step = v.tree->completed;
    rejected();
    clock.step = v.tree->completed + 1;
    clock.dt *= .5;
    rejected();
    clock.dt *= 2.;
    v.cellQr_hat.back() = 100.*a0;
    rejected();
    v.cellQr_hat.back() = 0.;
    v.tree->yy.front() = -1.;
    rejected();
}

void invalidInputs() {
    for (const auto* text : {"{alpha: 1., beta: .6}", "{alpha: .5}", "{asym: .5}",
              "{alpha: .6, beta: .7, expo: 2.3, asym: .5}", "{rmin: 0.}", "{rmin: .1}",
              "{rmin: abc}", "{alpha: .999999, beta: .9}", "{asym: .5, expo: 0.}",
              "{alpha: 0., beta: .8}", "{fa1: 0., fa3: -1.}", "{trmrst: -1.}", "{Pout: .nan}"}) {
        try { LegacyTreeParameters p(YAML::Load(text),radius,"carotid"); }
        catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error(std::string("accepted ")+text);
    }
}

#ifdef TEST_LEGACY_SST
// Optional, excluded from time-dependent CI gates. Replay the same
// dimensioned incident characteristic through both full outlet solvers.
void benchmark(int n) {
    auto cfg = configuration();
    LegacyTreeCache cache;
    std::vector<double> input(3*n), pressure, flow;
    for (int i=0; i<3*n; ++i) {
        const double t = 2.*pi*i/n;
        input[i] = .16+.23*std::sin(t)+.07*std::cos(4.*t)-.03*std::sin(13.*t);
    }
    double direct = 0., fast = 0., dp = 0., dq = 0.;
    for (bool accelerated : {false,true}) {
        auto node = cfg["network"][0];
        node["tree_convolution"] = accelerated ? "partitioned" : "direct";
        VesselPlan plan(cfg);
        auto& v = *plan.data()[0];
        v.initialSST(node,n,period,&cache);
        TimeInfo clock{};
        clock.Period = period;
        clock.tmstps = n;
        clock.dt = period/n;
        v.cellAr_hat.back() = pi*radius*radius;
        std::vector<double> p(3*n), q(3*n);
        using Timer = std::chrono::steady_clock;
        auto start = Timer::now();
        for (int i=0; i<3*n; ++i) {
            clock.step = i+1;
            v.cellQr_hat.back() = v.cellAr_hat.back()*input[i];
            solveOutletSST(v,clock,2);
            p[i] = v.tree->pL[clock.stSlot()]/pScale;
            q[i] = v.QMStar;
        }
        const double ms = std::chrono::duration<double,std::milli>(Timer::now()-start).count();
        if (accelerated) {
            fast = ms;
            for (int i=0; i<3*n; ++i) {
                dp = std::max(dp,std::abs(p[i]-pressure[i]));
                dq = std::max(dq,std::abs(q[i]-flow[i]));
            }
        } else {
            direct = ms;
            pressure = std::move(p);
            flow = std::move(q);
        }
    }
    std::cout << "comparison " << n << " direct_ms " << direct << " partitioned_ms " << fast
              << " speedup " << direct/fast << " dP_Pa " << dp << " dQ_m3_s " << dq << '\n';
    check(dp<1.e-6 && dq<1.e-15,"partitioned outlet mismatch");
}

void kernelCache() {
    auto cfg = configuration();
    auto node = cfg["network"][0];
    LegacyTreeCache cache;
    VesselPlan a(cfg), b(cfg);
    auto& l = *a.data()[0];
    auto& r = *b.data()[0];
    l.initialSST(node,17,period,&cache);
    node["Pout"] = 975.;
    r.initialSST(node,17,period,&cache);
    l.tree->pL.front() = -4.;
    check(cache.kernels.size()==1 && l.Pout==380. && r.Pout==975. &&
          l.tree->yy==r.tree->yy && l.tree->spectrum==r.tree->spectrum &&
          r.tree->pL.front()==0.,"kernel cache must isolate individual outlet state");
    node["trmrst"] = 10000.;
    r.initialSST(node,17,period,&cache);
    check(cache.kernels.size()==2 && r.tree->yy!=l.tree->yy,"terminal resistance cache key");
    node.remove("trmrst");
    r.initialSST(node,17,period*2.,&cache);
    r.initialSST(node,18,period,&cache);
    check(cache.kernels.size()==4 && r.tree->yy.size()==18,"period grid cache key");
}

double resistance(const Geometry& g, double r, double a, double b) {
    const double local = 8.*g.mu*g.lengthRatio/(pi*r*r*r);
    if (r<=g.cutoff) return local + g.leafR;
    return local + 1./(1./resistance(g,r*a,a,b)+1./resistance(g,r*b,a,b));
}

void spectrum(int n, bool custom, double beat = period) {
    auto cfg = configuration();
    Geometry g;
    g.root = radius;
    g.cutoff = .00093;
    g.asymmetry = .4048;
    g.exponent = 2.7;
    g.rho = rho;
    g.mu = mu;
    auto node = cfg["network"][0];
    node["rmin"] = g.cutoff;
    if (custom) {
        g.asymmetry = .59;
        g.exponent = 2.45;
        g.k1 = 1.2e6;
        g.k2 = -1400.;
        g.k3 = 4.8e5;
        g.leafR = 8.1e9;
        node["fa1"] = g.k1;
        node["fa2"] = g.k2;
        node["fa3"] = g.k3;
        node["trmrst"] = g.leafR*1.e-5;
        node["asym"] = g.asymmetry;
        node["expo"] = g.exponent;
    }
    const double a = std::pow(1.+std::pow(g.asymmetry,g.exponent/2.),-1./g.exponent);
    const double b = a*std::sqrt(g.asymmetry);
    if (n==7) {
        node.remove("asym");
        node.remove("expo");
        node["alpha"] = a;
        node["beta"] = b;
    }
    VesselPlan plan(cfg);
    std::vector<NetNode> nodes(2);
    nodes[1].nodeType = NodeBase::OUTLET;
    nodes[1].boundaryType = NodeBase::STRUCTURETREE;
    nodes[1].addFatherArtery(0);
    initialOutlet(cfg["network"],plan.data(),nodes,n,beat);
    const auto& v = *plan.data()[0];
    const auto& y = v.tree->yy;
    const Tree reference(g);
    double worst = 0., dc = 0.;
    for (int j=0; j<=n/2; ++j) {
        const double phase = 2.*pi*j/n;
        Complex actual{};
        for (int m=0; m<n; ++m) actual += y[m]*std::polar(1.,-phase*m);
        actual *= 10.*beat/n*qScale*pScale;
        Complex exact = 1./reference.impedance(Complex(0.,2.*pi*j/beat));
        if (2*j==n) exact = exact.real();
        if (j==0) dc = std::abs(actual*resistance(g,radius,a,b)-1.);
        check(actual.real()>0. && std::isfinite(std::abs(actual)) &&
              std::isfinite(std::abs(exact)),"nonpassive or invalid spectrum");
        worst = std::max(worst,std::abs(actual/exact-1.));
    }
    std::cout << "spectrum " << n << " T_s " << beat << " DC_rel " << dc << " max_rel " << worst << '\n';
    check(dc<1.e-11 && worst<1.e-10,"SST vs SI transmission line");
}
#endif
}

int main(int argc, char** argv) try {
    std::cout << std::setprecision(9);
#ifdef TEST_LEGACY_SST
    if (argc==2 && std::string(argv[1])=="--benchmark") {
        for (int n : {2048,4096,8192,16383,16384,65536}) benchmark(n);
        return 0;
    }
#endif
    check(argc==1,"unexpected arguments or legacy SST disabled");
    invalidInputs();
    for (int n : {1,2,7,8,31,64}) transient(n);
#ifdef TEST_LEGACY_SST
    for (int n : {128,129,255,256,257,513,997,2048,4097}) transient(n,true);
    kernelCache();
    for (int n : {1,2,7,8,63,64,96,127,193}) spectrum(n,n%2==1);
    // Numerical stress tests, not physiological beat lengths. Probe both
    // cancellation near DC and overflow of unscaled Bessel functions.
    spectrum(15,true,1.e8);
    spectrum(63,false,1.8e-4);
#endif
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
