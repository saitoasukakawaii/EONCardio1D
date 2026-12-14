#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eon::cardio1d {
namespace schur_detail {
using Vec=std::vector<double>;
using Mat=std::vector<Vec>;
inline void check(const Vec& v,std::size_t n){
    if(v.size()!=n||!std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("invalid Schur vector");
}
}
// Row-equilibrated partial-pivot LU, factored once, immutable across solves.
// Singular or ill-conditioned pivots fail closed; no diagonal regularization.
class CachedDenseLU {
    schur_detail::Mat lu_;
    schur_detail::Vec scale_;
    std::vector<std::size_t> order_;
public:
    explicit CachedDenseLU(schur_detail::Mat a):lu_(std::move(a)),scale_(lu_.size()),order_(lu_.size()){
        const auto n=lu_.size();if(!n)throw std::invalid_argument("empty dense factor");
        std::iota(order_.begin(),order_.end(),std::size_t{0});
        for(std::size_t i=0;i<n;++i){
            schur_detail::check(lu_[i],n);
            for(double x:lu_[i])scale_[i]=std::max(scale_[i],std::abs(x));
            if(scale_[i]==0.)throw std::runtime_error("zero dense factor row");
            for(double& x:lu_[i])x/=scale_[i];
        }
        for(std::size_t k=0;k<n;++k){
            auto p=k;
            for(std::size_t i=k+1;i<n;++i)if(std::abs(lu_[i][k])>std::abs(lu_[p][k]))p=i;
            if(!std::isfinite(lu_[p][k])||std::abs(lu_[p][k])<=64.*std::numeric_limits<double>::epsilon())
                throw std::runtime_error("singular dense factor pivot");
            std::swap(lu_[p],lu_[k]);std::swap(order_[p],order_[k]);
            for(std::size_t i=k+1;i<n;++i){
                const double m=lu_[i][k]/lu_[k][k];lu_[i][k]=m;
                for(std::size_t j=k+1;j<n;++j)lu_[i][j]-=m*lu_[k][j];
                schur_detail::check(lu_[i],n);
            }
        }
    }
    std::size_t size()const noexcept{return lu_.size();}
    schur_detail::Vec solve(const schur_detail::Vec& rhs)const{
        const auto n=size();schur_detail::check(rhs,n);schur_detail::Vec x(n);
        for(std::size_t i=0;i<n;++i){
            x[i]=rhs[order_[i]]/scale_[order_[i]];
            for(std::size_t j=0;j<i;++j)x[i]-=lu_[i][j]*x[j];
        }
        for(std::size_t i=n;i-->0;){
            for(std::size_t j=i+1;j<n;++j)x[i]-=lu_[i][j]*x[j];
            x[i]/=lu_[i][i];
        }
        schur_detail::check(x,n);return x;
    }
};

struct SchurEntry {std::size_t row,column;double value;};
// Sparse cross blocks use physical residual/state units. Duplicate entries
// are forbidden; all entries must be finite and in range.
class SparseCouplingBlock {
    std::size_t rows_,cols_;
    std::vector<SchurEntry> entries_;
public:
    SparseCouplingBlock(std::size_t rows,std::size_t cols,std::vector<SchurEntry> entries):
        rows_(rows),cols_(cols),entries_(std::move(entries)){
        if(!rows_||!cols_)throw std::invalid_argument("empty coupling block");
        for(const auto& e:entries_)if(e.row>=rows_||e.column>=cols_||!std::isfinite(e.value))
            throw std::invalid_argument("invalid coupling entry");
        std::sort(entries_.begin(),entries_.end(),[](auto a,auto b){
            return a.column<b.column||(a.column==b.column&&a.row<b.row);});
        for(std::size_t i=1;i<entries_.size();++i)if(entries_[i-1].row==entries_[i].row&&entries_[i-1].column==entries_[i].column)
            throw std::invalid_argument("duplicate coupling entry");
    }
    std::size_t rows()const noexcept{return rows_;}
    std::size_t cols()const noexcept{return cols_;}
    const std::vector<SchurEntry>& entries()const noexcept{return entries_;}
    schur_detail::Vec apply(const schur_detail::Vec& x)const{
        schur_detail::check(x,cols_);schur_detail::Vec y(rows_,0.);
        for(const auto& e:entries_)y[e.row]+=e.value*x[e.column];
        schur_detail::check(y,rows_);return y;
    }
};

// Invert [Atilde B; C D] via S = D - C*Atilde^-1*B.
// The caller must provide an owning, fixed linear inverse of Atilde.
// Factor only the small dense Schur block; no dense N1 x N0 cache.
class FrozenCoupledSchur {
public:
    using Inverse=std::function<schur_detail::Vec(const schur_detail::Vec&)>;
private:
    Inverse aInverse_;
    SparseCouplingBlock b_,c_;
    CachedDenseLU schur_;
    static schur_detail::Mat assemble(const Inverse& inv,const SparseCouplingBlock& b,
                                      const SparseCouplingBlock& c,schur_detail::Mat d){
        if(!inv||b.rows()!=c.cols()||b.cols()!=c.rows()||d.size()!=b.cols())
            throw std::invalid_argument("incompatible Schur blocks");
        for(const auto& row:d)schur_detail::check(row,b.cols());
        const auto& es=b.entries();std::size_t k=0;
        while(k<es.size()){
            const auto j=es[k].column;schur_detail::Vec rhs(b.rows(),0.);
            while(k<es.size()&&es[k].column==j){rhs[es[k].row]=es[k].value;++k;}
            const auto z=inv(rhs);schur_detail::check(z,b.rows());
            const auto cz=c.apply(z);
            for(std::size_t i=0;i<d.size();++i)d[i][j]-=cz[i];
        }
        return d;
    }
public:
    FrozenCoupledSchur(Inverse aInverse,SparseCouplingBlock b,SparseCouplingBlock c,schur_detail::Mat d):
        aInverse_(std::move(aInverse)),b_(std::move(b)),c_(std::move(c)),schur_(assemble(aInverse_,b_,c_,std::move(d))){}
    schur_detail::Vec apply(const schur_detail::Vec& rhs)const{
        using namespace schur_detail;
        const auto n=b_.rows(),m=b_.cols();
        if(m>std::numeric_limits<std::size_t>::max()-n)throw std::invalid_argument("coupled size overflow");
        check(rhs,n+m);const Vec r1(rhs.begin(),rhs.begin()+n),r0(rhs.begin()+n,rhs.end());
        auto y=aInverse_(r1);check(y,n);
        const auto cy=c_.apply(y);auto reduced=r0;
        for(std::size_t i=0;i<m;++i)reduced[i]-=cy[i];
        const auto z=schur_.solve(reduced);
        const auto bz=b_.apply(z),correction=aInverse_(bz);check(correction,n);
        for(std::size_t i=0;i<n;++i)y[i]-=correction[i];
        y.insert(y.end(),z.begin(),z.end());check(y,n+m);return y;
    }
};
} // namespace eon::cardio1d
