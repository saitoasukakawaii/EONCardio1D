#pragma once
#include "Multiport.hpp"
#include <cmath>
#include <optional>

namespace eon::cardio1d {
struct CycleStatus {
    std::size_t cycles, stableCycles, worstChannel;
    std::optional<double> error; // no comparison is possible on cycle 1
    bool converged;
};
// Streaming phase-matched maximum relative waveform norm. Only one cycle
// of state samples is stored. Each channel has a positive unit-aware floor.
class CycleMonitor {
    double start,period,tolerance;
    std::size_t phases,minimum,required,samples=0,cycles=0,streak=0;
    Vector floors,peak,difference;
    std::vector<Vector> history;
public:
    CycleMonitor(double origin,double cyclePeriod,std::size_t phaseSamples,Vector scales,
                 double tol,std::size_t minCycles=2,std::size_t stableCycles=1)
        :start(origin),period(cyclePeriod),tolerance(tol),phases(phaseSamples),
         minimum(minCycles),required(stableCycles),floors(std::move(scales)),
         peak(floors),difference(floors.size(),0.) {
        if(!std::isfinite(start)||!std::isfinite(period)||period<=0||!phases||
           !std::isfinite(tolerance)||tolerance<=0||minimum<2||!required||floors.empty()||
           !std::all_of(floors.begin(),floors.end(),[](double x){return std::isfinite(x)&&x>0;}))
            throw std::invalid_argument("invalid phase monitor controls");
        history.reserve(phases);
    }
    double nextTime() const {
        const long double elapsed=static_cast<long double>(period)*
            (static_cast<long double>(samples)+1)/static_cast<long double>(phases);
        const double t=static_cast<double>(static_cast<long double>(start)+elapsed);
        if(!std::isfinite(t))throw std::runtime_error("phase monitor time overflow");
        return t;
    }
    std::optional<CycleStatus> observe(double time,const Vector& values) {
        const double target=nextTime();
        if(!std::isfinite(time)||time!=target)throw std::invalid_argument("sample is not at the scheduled cardiac phase");
        finiteVector(values,floors.size());
        const auto phase=samples%phases;
        if(cycles==0)history.push_back(values);
        else {
            for(std::size_t i=0;i<values.size();++i) {
                const auto old=history[phase][i];
                peak[i]=std::max({peak[i],std::abs(old),std::abs(values[i])});
                difference[i]=std::max(difference[i],std::abs(values[i]-old));
            }
            history[phase]=values;
        }
        ++samples;
        if(phase+1!=phases)return std::nullopt;
        ++cycles;
        if(cycles==1)return CycleStatus{cycles,0,0,std::nullopt,false};
        double error=0;std::size_t worst=0;
        for(std::size_t i=0;i<floors.size();++i){const double e=difference[i]/peak[i];
            if(!std::isfinite(e))throw std::runtime_error("nonfinite waveform difference");
            if(e>error){error=e;worst=i;}
        }
        streak=error<tolerance?streak+1:0;
        peak=floors;std::fill(difference.begin(),difference.end(),0.);
        return CycleStatus{cycles,streak,worst,error,cycles>=minimum&&streak>=required};
    }
};
} // namespace eon::cardio1d
