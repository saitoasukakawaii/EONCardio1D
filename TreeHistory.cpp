#include "TreeHistory.h"
#include <fftw3.h>
#include <algorithm>
#include <complex>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace eon::cardio1d::legacy {
namespace {
struct DestroyPlan {
    void operator()(fftw_plan plan) const noexcept {
        const std::lock_guard lock(plannerMutex());
        fftw_destroy_plan(plan);
    }
};
using Plan = std::unique_ptr<std::remove_pointer_t<fftw_plan>,DestroyPlan>;

// Gardner (1995), zero-delay nonuniform partitioning. At each multiple
// of L accepted pressures, convolve the last L with taps [L,2L). The
// earliest result belongs to the very next time step, so no future
// pressure or predictor enters the solve. The final band may be short.
struct Band {
    const std::size_t length, outputs;
    std::vector<double> work;
    std::vector<std::complex<double>> bins, filter;
    Plan forward, backward;

    Band(std::size_t l, std::span<const double> taps)
        : length(l), outputs(l+taps.size()-1), work(2*l), bins(l+1), filter(l+1) {
        auto* spectrum = reinterpret_cast<fftw_complex*>(bins.data());
        {
            const std::lock_guard lock(plannerMutex());
            forward.reset(fftw_plan_dft_r2c_1d(int(2*l),work.data(),spectrum,FFTW_ESTIMATE));
            backward.reset(fftw_plan_dft_c2r_1d(int(2*l),spectrum,work.data(),FFTW_ESTIMATE));
        }
        if (!forward || !backward) throw std::runtime_error("cannot plan structured-tree FFT");
        std::fill(work.begin(),work.end(),0.);
        std::copy(taps.begin(),taps.end(),work.begin());
        fftw_execute(forward.get());
        // FFTW leaves both transforms unnormalised.
        for (std::size_t j=0; j<bins.size(); ++j) filter[j]=bins[j]/double(2*l);
    }

    void add(std::span<const double> p, std::size_t end, std::span<double> pending,
             std::size_t head) noexcept {
        const std::size_t wrap = length > end ? length-end : 0;
        std::copy_n(p.end()-wrap,wrap,work.begin());
        std::copy_n(p.begin()+(end+wrap-length),length-wrap,work.begin()+wrap);
        std::fill(work.begin()+length,work.end(),0.);
        fftw_execute(forward.get());
        for (std::size_t j=0; j<bins.size(); ++j) bins[j] *= filter[j];
        fftw_execute(backward.get());

        // outputs <= N-1, exactly one wrap at most.
        const auto first = std::min(outputs,pending.size()-head);
        for (std::size_t j=0; j<first; ++j) pending[head+j] += work[j];
        for (std::size_t j=first; j<outputs; ++j) pending[j-first] += work[j];
    }
};

class Partitioned final : public TreeHistory {
    std::vector<double> pending;
    std::vector<std::unique_ptr<Band>> bands;
    std::size_t head=0;
public:
    explicit Partitioned(std::span<const double> taps) : pending(taps.size()) {
        for (std::size_t l=firstLag; l<taps.size(); l*=2) {
            if (l>std::numeric_limits<int>::max()/2)
                throw std::invalid_argument("structured-tree FFT exceeds library size limit");
            bands.push_back(std::make_unique<Band>(l,taps.subspan(l,std::min(l,taps.size()-l))));
        }
    }

    double current() const noexcept override { return pending[head]; }
    void commit(std::span<const double> p, int slot, std::uint64_t step) noexcept override {
        pending[head]=0.;
        if (++head==pending.size()) head=0;
        for (auto& band : bands) {
            if (step & (band->length-1)) break; // lengths are successive powers of two
            band->add(p,std::size_t(slot)+1,pending,head);
        }
    }
};
} // namespace

std::unique_ptr<TreeHistory> makeTreeHistory(std::span<const double> kernel) {
    if (kernel.size()<=TreeHistory::firstLag) return {};
    return std::make_unique<Partitioned>(kernel);
}
} // namespace eon::cardio1d::legacy
