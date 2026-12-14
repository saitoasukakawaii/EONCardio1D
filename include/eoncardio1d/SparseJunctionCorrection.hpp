#pragma once
#include "SparseEndpointLU.hpp"
#include "VesselBlockPreconditioner.hpp"
#include <memory>
#include <optional>

namespace eon::cardio1d {
// Contiguous vessel [all A, all Q] slices. The supplied local inverse must
// be the restriction of the supplied global block-diagonal inverse.
struct EndpointPartition {std::size_t offset,size;};
struct SparseEndpointStats {std::size_t rows=0,reducedEntries=0,factorEntries=0,localSolves=0;};
class FrozenSparseJunctionCorrection {
public:
    using Inverse=FrozenCoupledSchur::Inverse;
    using LocalInverse=std::function<schur_detail::Vec(std::size_t,const schur_detail::Vec&)>;
private:
    std::size_t size_;
    Inverse base_;
    std::vector<std::size_t> rows_;
    std::optional<SparseCouplingBlock> v_;
    std::optional<SparseEndpointLU> factor_;
    SparseEndpointStats stats_;
    schur_detail::Vec solveBase(const schur_detail::Vec& r)const{
        schur_detail::check(r,size_);auto y=base_(r);schur_detail::check(y,size_);return y;
    }
public:
    FrozenSparseJunctionCorrection(std::size_t size,Inverse base,LocalInverse local,
        const std::vector<EndpointPartition>& partitions,std::vector<SchurEntry> entries,
        std::size_t maxEntries=SparseEndpointLU::defaultMaxEntries):size_(size),base_(std::move(base)){
        using namespace schur_detail;
        if(!size_||!base_||!local||!maxEntries||partitions.empty())throw std::invalid_argument("invalid sparse junction controls");
        std::size_t end=0;
        for(const auto& p:partitions){if(p.offset!=end||!p.size||p.size>size_-end)throw std::invalid_argument("invalid endpoint partition");end+=p.size;}
        if(end!=size_)throw std::invalid_argument("incomplete endpoint partition");
        const auto owner=[&](std::size_t i){return static_cast<std::size_t>(std::upper_bound(partitions.begin(),partitions.end(),i,
            [](std::size_t index,const EndpointPartition& p){return index<p.offset;})-partitions.begin()-1);};
        for(const auto& e:entries){
            if(e.row>=size_||e.column>=size_||!std::isfinite(e.value))throw std::invalid_argument("invalid sparse junction entry");
            if(e.value!=0.)rows_.push_back(e.row);
        }
        std::sort(entries.begin(),entries.end(),[](auto a,auto b){return a.row<b.row||(a.row==b.row&&a.column<b.column);});
        for(std::size_t j=1;j<entries.size();++j)if(entries[j].row==entries[j-1].row&&entries[j].column==entries[j-1].column)
            throw std::invalid_argument("duplicate sparse junction entry");
        std::sort(rows_.begin(),rows_.end());rows_.erase(std::unique(rows_.begin(),rows_.end()),rows_.end());
        stats_.rows=rows_.size();if(rows_.empty())return;
        if(rows_.size()>maxEntries)throw std::invalid_argument("sparse junction row budget exceeded");
        std::vector<SchurEntry> compact;compact.reserve(entries.size());
        std::vector<std::vector<SchurEntry>> byVessel(partitions.size());
        for(auto e:entries)if(e.value!=0.){
            e.row=std::lower_bound(rows_.begin(),rows_.end(),e.row)-rows_.begin();compact.push_back(e);
            const auto k=owner(e.column);e.column-=partitions[k].offset;byVessel[k].push_back(e);
        }
        v_.emplace(rows_.size(),size_,std::move(compact));
        // S = I + V*T^-1*U. A single injected row is supported on
        // one vessel, so only that vessel's inverse and relevant sparse
        // columns are required. No global basis solve or N-by-rank cache.
        std::vector<SchurEntry> reduced;
        for(std::size_t j=0;j<rows_.size();++j){
            const auto k=owner(rows_[j]);const auto p=partitions[k];Vec rhs(p.size,0.);rhs[rows_[j]-p.offset]=1.;
            const auto z=local(k,rhs);check(z,p.size);++stats_.localSolves;
            std::map<std::size_t,double> column;column[j]=1.;
            for(const auto& e:byVessel[k]){auto& v=column[e.row];v+=e.value*z[e.column];if(!std::isfinite(v))throw std::runtime_error("nonfinite sparse reduced entry");}
            for(const auto& [i,v]:column)if(v!=0.){
                if(reduced.size()==maxEntries)throw std::runtime_error("sparse reduced matrix exceeds budget");
                reduced.push_back({i,j,v});
            }
        }
        stats_.reducedEntries=reduced.size();factor_.emplace(rows_.size(),std::move(reduced),maxEntries,true);
        stats_.factorEntries=factor_->factorEntries();
    }
    SparseEndpointStats stats()const noexcept{return stats_;}
    schur_detail::Vec apply(const schur_detail::Vec& rhs)const{
        using namespace schur_detail;
        auto y=solveBase(rhs);if(!factor_)return y;
        const auto z=factor_->solve(v_->apply(y));Vec injected(size_,0.);
        for(std::size_t j=0;j<rows_.size();++j)injected[rows_[j]]=z[j];
        const auto delta=solveBase(injected);for(std::size_t j=0;j<size_;++j)y[j]-=delta[j];
        check(y,size_);return y;
    }
};
// Both inverse callbacks own the same immutable vessel factors. The local
// callback is used only in construction; no external object lifetime needed.
inline FrozenSparseJunctionCorrection makeSparseJunctionCorrection(VesselBlockTridiagonal base,
    std::vector<SchurEntry> entries,std::size_t maxEntries=SparseEndpointLU::defaultMaxEntries){
    auto factors=std::make_shared<const VesselBlockTridiagonal>(std::move(base));
    std::vector<EndpointPartition> parts;parts.reserve(factors->layout().blocks().size());
    for(const auto& b:factors->layout().blocks())parts.push_back({b.areaOffset,2*b.cells});
    return FrozenSparseJunctionCorrection(factors->layout().size(),
        [factors](const schur_detail::Vec& r){return factors->apply(r);},
        [factors](std::size_t v,const schur_detail::Vec& r){return factors->applyVessel(v,r);},
        parts,std::move(entries),maxEntries);
}
} // namespace eon::cardio1d
