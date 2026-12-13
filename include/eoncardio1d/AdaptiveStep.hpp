#pragma once
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace eon::cardio1d {
struct RetryPolicy {
    double minimumStep=1e-9;
    double reduction=0.5;
    std::size_t maxRetries=12;
};
template<class Result> struct AdaptiveResult {
    Result result;
    double acceptedDt;
    std::size_t rejectedAttempts;
};
// The attempt is transactional: on a numerical failure it MUST roll back
// all domains before throwing runtime_error. A successful call commits once.
// Input/configuration errors are intentionally not retried.
template<class Attempt>
auto retryStep(double time,double requested,Attempt&& attempt,RetryPolicy policy={})
    -> AdaptiveResult<std::invoke_result_t<Attempt&,double>> {
    using R=std::invoke_result_t<Attempt&,double>;
    static_assert(std::is_nothrow_move_constructible_v<R>, "committed result must move without throwing");
    if(!std::isfinite(time) || !std::isfinite(requested) || requested<=0 ||
       !std::isfinite(policy.minimumStep) || policy.minimumStep<=0 ||
       !std::isfinite(policy.reduction) || policy.reduction<=0 || policy.reduction>=1 ||
       requested<policy.minimumStep)
        throw std::invalid_argument("invalid adaptive step policy");
    double h=requested;
    std::exception_ptr last;
    for(std::size_t failures=0;;++failures) {
        if(!std::isfinite(time+h) || time+h<=time) {
            if(last) std::rethrow_exception(last);
            throw std::invalid_argument("unrepresentable time step");
        }
        try { return {attempt(h),h,failures}; }
        catch(const std::runtime_error&) {
            last=std::current_exception();
            if(failures>=policy.maxRetries) std::rethrow_exception(last);
            const double next=h*policy.reduction;
            if(next<policy.minimumStep || next>=h) std::rethrow_exception(last);
            h=next;
        }
    }
}
} // namespace eon::cardio1d
