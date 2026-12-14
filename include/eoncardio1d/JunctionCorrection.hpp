#pragma once
#include "CoupledSchur.hpp"
#include <optional>

namespace eon::cardio1d {
// Frozen inverse of T + E, where T is the vessel-block approximation and
// E contains sparse cross-vessel endpoint rows. Write E = U V with U an
// injection into the distinct affected rows. Woodbury requires only a
// small dense factor of I + V T^-1 U, not a dense network Jacobian or a
// retained N-by-rank response cache. The supplied inverse must be fixed,
// owning and linear for the entire Krylov solve.
class FrozenJunctionCorrection {
public:
    using Inverse=FrozenCoupledSchur::Inverse;
    static constexpr std::size_t defaultMaxRows=256;
private:
    std::size_t size_;
    Inverse base_;
    std::vector<std::size_t> rows_;
    std::optional<SparseCouplingBlock> v_;
    std::optional<CachedDenseLU> factor_;
    schur_detail::Vec solveBase(const schur_detail::Vec& r)const{
        schur_detail::check(r,size_);auto y=base_(r);schur_detail::check(y,size_);return y;
    }
public:
    FrozenJunctionCorrection(std::size_t size,Inverse base,std::vector<SchurEntry> entries,
                             std::size_t maxRows=defaultMaxRows):size_(size),base_(std::move(base)){
        using namespace schur_detail;
        if(!size_||!base_||!maxRows)throw std::invalid_argument("invalid junction correction controls");
        for(const auto& e:entries){
            if(e.row>=size_||e.column>=size_||!std::isfinite(e.value))
                throw std::invalid_argument("invalid junction correction entry");
            if(e.value!=0.)rows_.push_back(e.row);
        }
        std::sort(rows_.begin(),rows_.end());rows_.erase(std::unique(rows_.begin(),rows_.end()),rows_.end());
        if(rows_.size()>maxRows)throw std::invalid_argument("junction correction exceeds dense endpoint row budget");
        // Validate duplicates even for explicitly zero coefficients.
        std::sort(entries.begin(),entries.end(),[](auto a,auto b){return a.row<b.row||(a.row==b.row&&a.column<b.column);});
        for(std::size_t i=1;i<entries.size();++i)if(entries[i].row==entries[i-1].row&&entries[i].column==entries[i-1].column)
            throw std::invalid_argument("duplicate junction correction entry");
        if(rows_.empty())return;
        std::vector<SchurEntry> compact;compact.reserve(entries.size());
        for(auto e:entries)if(e.value!=0.){
            e.row=std::lower_bound(rows_.begin(),rows_.end(),e.row)-rows_.begin();compact.push_back(e);
        }
        const auto k=rows_.size();v_.emplace(k,size_,std::move(compact));
        Mat s(k,Vec(k,0.));Vec rhs(size_,0.);
        for(std::size_t j=0;j<k;++j){
            rhs[rows_[j]]=1.;const auto z=v_->apply(solveBase(rhs));rhs[rows_[j]]=0.;
            for(std::size_t i=0;i<k;++i)s[i][j]=z[i]+(i==j?1.:0.);
        }
        factor_.emplace(std::move(s));
    }
    std::size_t correctionRows()const noexcept{return rows_.size();}
    schur_detail::Vec apply(const schur_detail::Vec& rhs)const{
        using namespace schur_detail;
        auto y=solveBase(rhs);
        if(!factor_)return y;
        const auto z=factor_->solve(v_->apply(y));Vec injected(size_,0.);
        for(std::size_t j=0;j<rows_.size();++j)injected[rows_[j]]=z[j];
        const auto delta=solveBase(injected);
        for(std::size_t i=0;i<size_;++i)y[i]-=delta[i];
        check(y,size_);return y;
    }
};
} // namespace eon::cardio1d
