#pragma once
#include <eoncardio1d/LoadedNetwork.hpp>

namespace reymond_projection {
using namespace eon::cardio1d;
// Reymond 2009 reference parameters. The normalized Senzaki curve is
// approximated with a double Hill profile with the peak fixed at 340 ms.
// Units of this reduced LV are mmHg, mL and s. No phase fitting.
struct LV {
    double volume=190.; // 15 + 14/0.08
    static double hill(double t) {
        const double x=std::pow(t/.7,1.9);
        return x/((1+x)*(1+std::pow(t/1.17,21.9)));
    }
    static double elasticity(double time) {
        static const double peak=[]{
            double l=0.,r=2.;
            for(int i=0;i<80;++i) {
                const double x=(2*l+r)/3,y=(l+2*r)/3;
                if(hill(x)<hill(y)) l=x; else r=y;
            }
            return (l+r)/2;
        }();
        return .08+2.52*hill(std::fmod(time,.8)*peak/.34)/hill(peak);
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
                commands[inlet].impedance=pressureToSI(.5*h*e)*1e6;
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
