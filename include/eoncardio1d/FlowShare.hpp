#pragma once

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d {

struct FlowShare {
    double weight;   // fraction of the parallel terminal conductance
    double target;   // requested fraction of the measured inlet flow
    double measured; // signed cycle mean outflow divided by the inlet mean
    double proximal; // R1, held fixed
};

// Correct after a settled pressure evaluation. Estimate the relative
// conductance still required under the measured branch pressure drops.
// Rescale all weights together to preserve the parallel RT exactly.
inline std::vector<double> correctedShares(std::span<const FlowShare> outlets,
                                           double rt, double relaxation) {
    if (!(rt>0. && std::isfinite(rt) && relaxation>0. && relaxation<=1.) || outlets.size()<2)
        throw std::invalid_argument("invalid WK3 flow split settings");
    std::vector<double> ratio, result(outlets.size());
    ratio.reserve(outlets.size());
    double total=0., requested=0.;
    for (const auto& o:outlets) {
        if (!(o.weight>0. && o.target>0. && o.measured>0. && std::isfinite(o.measured)
              && o.proximal>=0. && o.proximal*o.weight<rt))
            throw std::domain_error("WK3 split correction needs positive cycle means and R2");
        total+=o.weight;
        requested+=o.target;
        ratio.push_back(std::log(o.target)-std::log(o.measured));
    }
    if (std::abs(total-1.)>1.e-10 || std::abs(requested-1.)>1.e-10)
        throw std::invalid_argument("WK3 flow split fractions must sum to one");

    // A large correction may drive R1 past the desired total branch
    // resistance. Backtrack in log space until all distal loads are passive.
    for (int trial=0;trial<24;++trial,relaxation*=.5) {
        double largest=-INFINITY;
        for (size_t i=0;i<outlets.size();++i) {
            result[i]=std::log(outlets[i].weight)+relaxation*ratio[i];
            largest=std::max(largest,result[i]);
        }
        double sum=0.;
        for (auto& z:result) {
            z=std::exp(z-largest);
            sum+=z;
        }
        bool passive=true;
        for (size_t i=0;i<outlets.size();++i) {
            result[i]/=sum;
            const double resistance=rt/result[i];
            passive=passive && result[i]>0. && std::isfinite(resistance)
                    && resistance>outlets[i].proximal;
        }
        if (passive) return result;
    }
    throw std::runtime_error("cannot update WK3 flow split while preserving positive R2");
}

} // namespace eon::cardio1d
