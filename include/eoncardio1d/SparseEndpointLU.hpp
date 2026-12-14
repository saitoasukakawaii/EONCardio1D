#pragma once
#include "CoupledSchur.hpp"
#include <map>
#include <set>

namespace eon::cardio1d {
// Row-equilibrated sparse LU with partial row pivoting. Natural column
// or reverse Cuthill-McKee ordering, deterministic pivots, and fill budget.
class SparseEndpointLU {
    using Row=std::map<std::size_t,double>;
    // Pivot-order packed rows, with the diagonal position cached per row.
    std::vector<std::size_t> offsets_,diagonal_,columns_,rhsIndices_,permutation_;
    schur_detail::Vec values_,scales_;
public:
    static constexpr std::size_t defaultMaxEntries=2000000;
    SparseEndpointLU(std::size_t n,std::vector<SchurEntry> entries,
                     std::size_t maxEntries=defaultMaxEntries,bool reorder=false){
        if(!n||!maxEntries||n>maxEntries)throw std::invalid_argument("invalid sparse endpoint budget");
        if(entries.size()>maxEntries)throw std::invalid_argument("sparse endpoint input exceeds budget");
        std::vector<Row> rows(n);schur_detail::Vec rowScales(n);std::size_t nnz=0;
        offsets_.resize(n+1);diagonal_.resize(n);rhsIndices_.resize(n);scales_.resize(n);permutation_.reserve(n);
        columns_.reserve(entries.size());values_.reserve(entries.size());
        for(const auto& e:entries)if(e.row>=n||e.column>=n||!std::isfinite(e.value))throw std::invalid_argument("invalid sparse endpoint entry");
        if(reorder){
            // Symmetrize the structural graph only, never the numerical matrix.
            std::vector<std::vector<std::size_t>> graph(n);
            for(const auto& e:entries)if(e.row!=e.column&&e.value!=0.){
                graph[e.row].push_back(e.column);graph[e.column].push_back(e.row);
            }
            for(auto& neighbors:graph){std::sort(neighbors.begin(),neighbors.end());neighbors.erase(std::unique(neighbors.begin(),neighbors.end()),neighbors.end());}
            std::vector<std::size_t> roots(n);std::iota(roots.begin(),roots.end(),0);
            const auto degreeLess=[&](std::size_t a,std::size_t b){return graph[a].size()<graph[b].size()||(graph[a].size()==graph[b].size()&&a<b);};
            std::sort(roots.begin(),roots.end(),degreeLess);
            std::vector<bool> seen(n,false);
            for(auto root:roots)if(!seen[root]){
                const auto begin=permutation_.size();seen[root]=true;permutation_.push_back(root);
                for(std::size_t k=begin;k<permutation_.size();++k){
                    auto& neighbors=graph[permutation_[k]];std::sort(neighbors.begin(),neighbors.end(),degreeLess);
                    for(auto j:neighbors)if(!seen[j]){seen[j]=true;permutation_.push_back(j);}
                }
                std::reverse(permutation_.begin()+begin,permutation_.end());
            }
        }else{permutation_.resize(n);std::iota(permutation_.begin(),permutation_.end(),0);}
        std::vector<std::size_t> inverse(n);for(std::size_t i=0;i<n;++i)inverse[permutation_[i]]=i;
        for(const auto& e:entries){
            const auto i=inverse[e.row],j=inverse[e.column];
            if(!rows[i].emplace(j,e.value).second)throw std::invalid_argument("duplicate sparse endpoint entry");
            rowScales[i]=std::max(rowScales[i],std::abs(e.value));
            if(++nnz>maxEntries)throw std::invalid_argument("sparse endpoint input exceeds budget");
        }
        // Column incidence contains only rows not yet selected as pivots.
        std::vector<std::set<std::size_t>> active(n);
        for(std::size_t i=0;i<n;++i){
            if(rowScales[i]==0.)throw std::runtime_error("zero sparse endpoint row");
            for(auto it=rows[i].begin();it!=rows[i].end();){
                it->second/=rowScales[i];
                if(it->second==0.){it=rows[i].erase(it);--nnz;}
                else{active[it->first].insert(i);++it;}
            }
        }
        for(std::size_t k=0;k<n;++k){
            double best=0.;std::size_t p=n;
            for(auto i:active[k]){const double v=std::abs(rows[i].at(k));if(v>best){best=v;p=i;}}
            if(p==n||!std::isfinite(best)||best<=64.*std::numeric_limits<double>::epsilon())
                throw std::runtime_error("singular sparse endpoint pivot");
            const auto& pivot=rows[p];
            for(auto it=pivot.lower_bound(k);it!=pivot.end();++it)active[it->first].erase(p);
            // active[k] is not changed inside the trailing update.
            for(auto i:active[k]){
                auto& row=rows[i];const double m=row.at(k)/pivot.at(k);
                if(!std::isfinite(m))throw std::runtime_error("nonfinite sparse endpoint multiplier");
                row[k]=m;
                for(auto it=pivot.upper_bound(k);it!=pivot.end();++it){
                    const auto j=it->first;auto q=row.find(j);
                    const double v=(q==row.end()?0.:q->second)-m*it->second;
                    if(!std::isfinite(v))throw std::runtime_error("nonfinite sparse endpoint update");
                    if(v==0.){if(q!=row.end()){row.erase(q);active[j].erase(i);--nnz;}}
                    else if(q!=row.end())q->second=v;
                    else{if(nnz==maxEntries)throw std::runtime_error("sparse endpoint factor exceeds fill budget");row.emplace(j,v);active[j].insert(i);++nnz;}
                }
            }
            active[k].clear();
            // This pivot can never participate in another elimination. Pack
            // in ascending column order and release its tree nodes now.
            // nnz still counts both packed and unprocessed factor entries.
            rhsIndices_[k]=permutation_[p];scales_[k]=rowScales[p];
            for(const auto& [j,v]:pivot){
                if(j==k)diagonal_[k]=values_.size();
                columns_.push_back(j);values_.push_back(v);
            }
            offsets_[k+1]=values_.size();rows[p].clear();
        }
        if(values_.size()!=nnz)throw std::logic_error("sparse endpoint factor accounting");
    }
    std::size_t size()const noexcept{return permutation_.size();}
    std::size_t factorEntries()const noexcept{return values_.size();}
    schur_detail::Vec solve(const schur_detail::Vec& rhs)const{
        const auto n=size();schur_detail::check(rhs,n);schur_detail::Vec x(n);
        for(std::size_t k=0;k<n;++k){
            x[k]=rhs[rhsIndices_[k]]/scales_[k];
            for(auto j=offsets_[k];j<diagonal_[k];++j)x[k]-=values_[j]*x[columns_[j]];
        }
        for(std::size_t k=n;k-->0;){
            for(auto j=diagonal_[k]+1;j<offsets_[k+1];++j)x[k]-=values_[j]*x[columns_[j]];
            x[k]/=values_[diagonal_[k]];
        }
        schur_detail::check(x,n);schur_detail::Vec out(n);
        for(std::size_t i=0;i<n;++i)out[permutation_[i]]=x[i];
        return out;
    }
};
} // namespace eon::cardio1d
