#include "eoncardio1d/TerminalPeriod.hpp"
#include "eoncardio1d/FlowShare.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eon::cardio1d;

void close(double computed, double expected, double tolerance=3.e-13) {
    if (!std::isfinite(computed) || !std::isfinite(expected) ||
        std::abs(computed-expected)>tolerance*std::max(1.,std::abs(expected))) {
        std::cerr << computed << " != " << expected << '\n';
        throw std::runtime_error("period map disagrees with reference");
    }
}

template<class F> void rejects(F test) {
    try { test(); } catch (const std::logic_error&) { return; }
    throw std::runtime_error("accepted an invalid WK3 period");
}

// Independent integrating-factor quadrature over a nonuniform period with
// backflow. Include the last-to-first ramp and a nonzero reservoir.
void linearInput() {
    constexpr std::array t{0.,.037,.08,.183,.221,.813,.91};
    constexpr std::array q{1.e-5,2.1e-5,-3.7e-6,1.e-4,4.e-5,-2.e-6,1.e-5};
    constexpr int n=4096;
    for (const double tau:{.03,.4,3.,1.e3,1.e12}) {
        const TerminalLoad load{1.e7,7.e7,tau/7.e7,1435.};
        TerminalPeriod map(load);
        long double integral=0., mean=0.;
        for (size_t k=1;k<t.size();++k) {
            const double h=t[k]-t[k-1];
            map.linear(h,q[k-1],q[k]);
            mean+=h*.5*(q[k-1]+q[k]);
            for (int i=0;i<=n;++i) {
                const long double s=static_cast<long double>(i)/n;
                const long double f=(1.-s)*q[k-1]+s*q[k];
                const int w=i==0 || i==n ? 1 : i%2==0 ? 2 : 4;
                const auto decay=std::exp(((1.-s)*t[k-1]+s*t[k]-t.back())/tau);
                integral+=w*decay*f*h/(3*n);
            }
        }
        const double expected=load.reservoir+load.rd*integral/(-tau*std::expm1(-t.back()/tau));
        close(map.periodicPc(),expected,2.e-12);
        close(map.endPc(expected),expected,2.e-12);
        close(map.retained(),std::exp(-t.back()/tau));
        close(map.duration(),t.back());
        close(map.meanFlow()/static_cast<double>(mean/t.back()),1.);
    }
}

void flowShares() {
    // Analogue with three different geometric resistances in series
    // with the terminal loads. Keep RT and the proximal terms fixed.
    constexpr double rt=1.2e8;
    constexpr std::array geometry{1.1e7,1.5e8,5.4e8};
    std::array<FlowShare,3> ends{{
        {.63,.63,0.,3.e7}, {.31,.31,0.,8.e7}, {.06,.06,0.,8.e8}
    }};
    double worst=0.;
    for (int k=0;k<40;++k) {
        double sum=0.;
        for (size_t i=0;i<ends.size();++i) {
            ends[i].measured=1./(rt/ends[i].weight+geometry[i]);
            sum+=ends[i].measured;
        }
        worst=0.;
        for (auto& e:ends) {
            e.measured/=sum;
            worst=std::max(worst,std::abs(e.measured/e.target-1.));
        }
        if (k==0 && worst<.1) throw std::runtime_error("geometric resistance test too weak");
        const auto weights=correctedShares(ends,rt,.8);
        double conductance=0.;
        for (size_t i=0;i<ends.size();++i) {
            const double distal=rt/weights[i]-ends[i].proximal;
            if (!(distal>0.)) throw std::runtime_error("negative corrected distal resistance");
            conductance+=1./(ends[i].proximal+distal);
            ends[i].weight=weights[i];
        }
        close(1./conductance,rt);
    }
    close(worst,0.,1.e-10);
    const std::array<FlowShare,2> adverse{{{.4,.86,.2,2.e8},{.6,.14,.8,1.e7}}};
    const auto damped=correctedShares(adverse,rt,1.);
    if (!(damped[0]>.4 && damped[0]<.6))
        throw std::runtime_error("WK3 share backtracking did not protect R2");
    auto bad=ends;
    bad[0].measured=-.1;
    rejects([&]{ correctedShares(bad,rt,1.); });
    rejects([&]{ correctedShares(ends,rt,0.); });
    rejects([&]{ correctedShares(ends,rt,1.01); });
    rejects([&]{ correctedShares(ends,0.,1.); });
    bad=ends;
    bad[0].target=.71;
    rejects([&]{ correctedShares(bad,rt,1.); });
}

void heldInput(bool exponential) {
    constexpr TerminalLoad load{2.e7,1.e8,2.e-9,1435.};
    constexpr std::array duration{.08,.014,.3,.001,.056};
    constexpr std::array q{1.e-5,-3.e-5,2.e-5,-3.e-6,4.e-5};
    TerminalPeriod map(load);
    double retained=1.;
    for (size_t i=0;i<q.size();++i) {
        const double x=duration[i]/(load.rd*load.compliance);
        map.held(duration[i],q[i],exponential);
        retained*=exponential ? std::exp(-x) : 1.-x;
    }
    close(map.retained(),retained);
    double pc=9700.;
    for (int k=0;k<80;++k) {
        const double start=pc;
        double pressure=0.;
        for (size_t i=0;i<q.size();++i) {
            if (exponential) {
                const auto step=trialLoad(load,pc,q[i],duration[i]);
                pressure+=step.pressure*duration[i];
                pc=step.nextPc;
            } else {
                pressure+=(pc+load.rp*q[i])*duration[i];
                pc+=duration[i]/load.compliance*(q[i]-(pc-load.reservoir)/load.rd);
            }
        }
        close(map.endPc(start),pc);
        const double mean=load.reservoir+(load.rp+load.rd)*map.meanFlow();
        close(mean-map.tau()*(pc-start)/map.duration(),pressure/map.duration());
    }
    close(map.periodicPc(),pc);
    if (exponential) {
        // Pfaller et al., Eq. (23), for the prescribed repeating flow.
        const double p1=map.endPc(9700.);
        close((map.periodicPc()-p1)/(p1-9700.),1./std::expm1(map.duration()/map.tau()));
    }
}
} // namespace

int main() {
    linearInput();
    flowShares();
    heldInput(false);
    heldInput(true);
    TerminalPeriod slow({0.,1.,1.e20,0.});
    slow.held(1.,419.,true);
    close(slow.periodicPc(),419.);
    TerminalPeriod fast({0.,1.,1.e-20,0.});
    fast.linear(1.,1.e20,0.);
    close(fast.periodicPc(),1.);
    TerminalPeriod stiff({0.,1.,1.,0.});
    stiff.held(45.,0.,true);
    close(stiff.endPc(std::exp(45.)),1.);
    TerminalPeriod invalid({0.,1.,1.,0.});
    rejects([&]{ invalid.meanFlow(); });
    rejects([&]{ invalid.periodicPc(); });
    rejects([&]{ invalid.held(2.,1.,false); });
    rejects([&]{ invalid.held(.1,NAN,true); });
    rejects([&]{ invalid.linear(-1.,1.,2.); });
    rejects([&]{ invalid.linear(.5,INFINITY,2.); });
    rejects([&]{ invalid.endPc(NAN); });
    rejects([]{ TerminalPeriod load({0.,1.,0.,1.}); });
    rejects([]{ TerminalPeriod load({1.,1.e200,1.e200,0.}); });
}
