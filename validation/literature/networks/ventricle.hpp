#pragma once
#include <eoncardio1d/LoadedNetwork.hpp>
#include <array>
#include <algorithm>

namespace reymond_projection {
using namespace eon::cardio1d;
// Reymond et al. (2009), Fig. 1B and Eqs. 18-20. Reduced ideal valves.
// Units of this reduced LV are mmHg, mL and s. No phase fitting.
struct LV {
    double volume=190.; // 15 + 14/0.08
    static constexpr double kappa=0.0005; // s/mL
    static double elasticity(double time) {
        // Approximate trace of E*N on the 1460x509 Fig 1 raster. Abscissae
        // relative to the 340 ms tick; ordinates relative to the diastolic
        // plateau. Close the diastolic ends and map the span to [Emin,Emax].
        struct Point { double x,y; };
        static constexpr Point profile[]={
            {800,413},{810,397},{816,391},{829,363},{840,342},{855,311},
            {875,269},{890,237},{910,196},{930,154},{941,137},{953,122},
            {964,110},{978,99},{991,91},{999,86},{1022,85},{1029,91},
            {1035,100},{1042,115},{1050,141},{1060,183},{1070,229},
            {1080,273},{1090,307},{1100,337},{1110,359},{1120,376},
            {1130,389},{1140,397},{1150,403},{1160,407},{1180,412},{1200,413}
        };
        const double x=800.+222.*std::fmod(time,.8)/.34;
        const auto p=std::upper_bound(std::begin(profile),std::end(profile),x,
                         [](double a,Point b){return a<b.x;});
        if(p==std::end(profile) || p==std::begin(profile))return .08;
        const auto a=p[-1],b=*p;
        const double y=std::lerp(a.y,b.y,(x-a.x)/(b.x-a.x));
        return .08+2.52*(413.-y)/328.;
    }
    Trial advance(CoupledNetwork& net,std::vector<Outlet>& loads,double h) {
        const double e=elasticity(net.time()+h*.5);
        const double lv=e*(volume-15.);
        std::vector<PortCommand> commands;
        std::size_t inlet=0,k=0;
        for(const auto& p:net.ports()) {
            if(p.end==End::inlet) {
                inlet=commands.size();
                commands.push_back({p.node,Control::outflow,0.});
            } else {
                const auto& l=loads.at(k++);
                const auto a=trialLoad(l.law,l.pc,0.,h);
                commands.push_back({p.node,Control::impedance,a.pressure,a.dPressureDFlow});
            }
        }
        if(k!=loads.size() || commands.size()!=k+1)throw std::invalid_argument("LV topology");
        try {
            Trial r{net.trialStep(h,commands),{},{},0,1};
            if(r.step.ports.at(inlet).meanPressure<pressureToSI(lv)) {
                net.rollback();
                // Negative outward flux empties the LV. Include midpoint volume
                // in the pressure impedance to avoid time-lagged ejection.
                commands[inlet].control=Control::impedance;
                commands[inlet].value=pressureToSI(lv);
                // P* is frozen at the beginning-of-step volume for Rint.
                // Outward flow is negative for ventricular ejection.
                commands[inlet].impedance=pressureToSI(.5*h*e+kappa*lv)*1e6;
                r.step=net.trialStep(h,commands);
                ++r.networkTrials;
            }
            const auto& p=r.step.ports.at(inlet);
            if(p.outwardVolume>1e-16 || r.step.substeps!=1 ||
               !std::isfinite(r.step.volumeResidual) || std::abs(r.step.volumeResidual)>1e-14)
                throw std::runtime_error("LV transfer");
            double next=volume+1e6*p.outwardVolume;
            if(lv<14 && p.outwardVolume==0)
                next+=(15+14/e-volume)*(-std::expm1(-e*h/.003));
            if(!std::isfinite(next) || next<=15) throw std::runtime_error("LV volume");
            k=0;
            for(std::size_t j=0;j<commands.size();++j)if(j!=inlet) {
                const auto& f=r.step.ports[j];
                const double q=f.fluxState.outflow;
                auto a=trialLoad(loads[k].law,loads[k].pc,q,h);
                if(std::abs(a.pressure-f.meanPressure)>1e-5 ||
                   std::abs(f.outwardVolume-a.storageChange-a.distalVolume)>1e-16)
                    throw std::runtime_error("LV case outlet mismatch");
                r.flows.push_back(q);r.loads.push_back(a);
                ++k;
            }
            net.commitPrepared();
            for(std::size_t j=0;j<loads.size();++j) {
                loads[j].pc=r.loads[j].nextPc;loads[j].q=r.flows[j];
            }
            volume=next;
            return r;
        } catch(...) {net.rollback();throw;}
    }
};
}
