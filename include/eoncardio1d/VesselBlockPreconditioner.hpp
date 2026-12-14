#pragma once
#include "NetworkResidual.hpp"
#include <algorithm>
#include <array>

namespace eon::cardio1d {
namespace vessel_pc_detail {
using Pair=std::array<double,2>;
struct Block {double a=0.,b=0.,c=0.,d=0.;};
inline bool finite(Block m){return std::isfinite(m.a)&&std::isfinite(m.b)&&std::isfinite(m.c)&&std::isfinite(m.d);}
inline bool zero(Block m){return m.a==0.&&m.b==0.&&m.c==0.&&m.d==0.;}
inline Block operator+(Block x,Block y){return {x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
inline Block operator-(Block x,Block y){return {x.a-y.a,x.b-y.b,x.c-y.c,x.d-y.d};}
inline Block operator*(double s,Block m){return {s*m.a,s*m.b,s*m.c,s*m.d};}
inline Block operator*(Block x,Block y){return {x.a*y.a+x.b*y.c,x.a*y.b+x.b*y.d,x.c*y.a+x.d*y.c,x.c*y.b+x.d*y.d};}
inline Pair operator*(Block x,Pair y){return {x.a*y[0]+x.b*y[1],x.c*y[0]+x.d*y[1]};}
inline Pair operator-(Pair x,Pair y){return {x[0]-y[0],x[1]-y[1]};}
// Row-equilibrate the two equations before testing the determinant.
// A rejected local pivot is not silently regularized.
inline Block inverse(Block m){
    const double s=std::max(std::abs(m.a),std::abs(m.b));
    const double t=std::max(std::abs(m.c),std::abs(m.d));
    if(!finite(m)||s<=0.||t<=0.)throw std::runtime_error("invalid vessel block pivot");
    const double a=m.a/s,b=m.b/s,c=m.c/t,d=m.d/t;
    const double det=a*d-b*c;
    if(!std::isfinite(det)||std::abs(det)<=64.*std::numeric_limits<double>::epsilon())
        throw std::runtime_error("singular vessel block pivot");
    const Block inv{(d/det)/s,(-b/det)/t,(-c/det)/s,(a/det)/t};
    if(!finite(inv))throw std::runtime_error("nonfinite vessel block inverse");
    return inv;
}
} // namespace vessel_pc_detail

// Per-vessel ordering follows CellResidualLayout. Each row is in the
// coordinates (A,Q/c_ref); both residual and state use that same scaling.
struct VesselBlockRow {vessel_pc_detail::Block lower,diagonal,upper;};
class VesselBlockTridiagonal {
    struct Factor {vessel_pc_detail::Block multiplier,inverse,upper;};
    CellResidualLayout layout_;
    std::vector<double> speed_;
    std::vector<Factor> factor_;
public:
    VesselBlockTridiagonal(const CellResidualLayout& layout,std::span<const VesselBlockRow> rows,
                           std::span<const double> speeds):layout_(layout),speed_(speeds.begin(),speeds.end()){
        using namespace vessel_pc_detail;
        if(rows.size()!=layout_.size()/2||speed_.size()!=layout_.blocks().size())
            throw std::invalid_argument("vessel preconditioner shape");
        factor_.reserve(rows.size());std::size_t k=0;
        for(std::size_t v=0;v<speed_.size();++v){
            if(!std::isfinite(speed_[v])||speed_[v]<=0.)throw std::invalid_argument("invalid vessel scaling speed");
            const auto n=layout_.blocks()[v].cells;
            for(std::size_t j=0;j<n;++j,++k){
                const auto r=rows[k];
                if(!finite(r.lower)||!finite(r.diagonal)||!finite(r.upper)||
                   (j==0&&!zero(r.lower))||(j+1==n&&!zero(r.upper)))
                    throw std::invalid_argument("invalid vessel block row or cross-vessel entry");
                Block mult{},pivot=r.diagonal;
                if(j){mult=r.lower*factor_.back().inverse;pivot=pivot-mult*factor_.back().upper;}
                if(!finite(mult))throw std::runtime_error("nonfinite vessel elimination multiplier");
                factor_.push_back({mult,inverse(pivot),r.upper});
            }
        }
    }
    const CellResidualLayout& layout()const noexcept{return layout_;}
private:
    void applyBlock(std::size_t v,std::span<const double> rhs,std::span<double> out)const{
        using namespace vessel_pc_detail;
        const auto& b=layout_.blocks()[v];const auto n=b.cells,start=b.areaOffset/2;const double s=speed_[v];
        auto get=[&](std::size_t j){return Pair{out[j],out[n+j]};};
        auto put=[&](std::size_t j,Pair y){out[j]=y[0];out[n+j]=y[1];};
        for(std::size_t j=0;j<n;++j){
            Pair y{rhs[j],rhs[n+j]/s};
            if(j)y=y-factor_[start+j].multiplier*get(j-1);
            put(j,y);
        }
        for(std::size_t j=n;j-->0;){
            auto y=get(j);const auto& f=factor_[start+j];
            if(j+1<n)y=y-f.upper*get(j+1);
            put(j,f.inverse*y);
        }
        for(std::size_t j=0;j<n;++j)out[n+j]*=s;
    }
public:
    // Restriction of the same frozen inverse to one contiguous vessel.
    std::vector<double> applyVessel(std::size_t v,std::span<const double> rhs)const{
        if(v>=speed_.size()||rhs.size()!=2*layout_.blocks()[v].cells)
            throw std::invalid_argument("local vessel preconditioner shape");
        for(double x:rhs)if(!std::isfinite(x))throw std::invalid_argument("nonfinite local vessel RHS");
        std::vector<double> out(rhs.size());applyBlock(v,rhs,out);
        for(double x:out)if(!std::isfinite(x))throw std::runtime_error("nonfinite local vessel solution");
        return out;
    }
    std::vector<double> apply(std::span<const double> rhs)const{
        layout_.validateVector(rhs);std::vector<double> out(rhs.size());
        for(std::size_t v=0;v<speed_.size();++v){
            const auto& b=layout_.blocks()[v];
            applyBlock(v,rhs.subspan(b.areaOffset,2*b.cells),std::span<double>(out).subspan(b.areaOffset,2*b.cells));
        }
        layout_.validateVector(out);return out;
    }
};

// Frozen first-order Rusanov approximation to I-dt*dL/dU.
// Actual MUSCL, HLL, junction, geometry and port derivatives remain in JVP.
// Boundary ghosts are held fixed; there is no cross-vessel factorization.
struct FrozenVesselCell {double area,velocity,waveSpeed,friction;};
inline VesselBlockTridiagonal makeVesselBlockTridiagonal(const CellResidualLayout& layout,
    std::span<const FrozenVesselCell> cells,double dt){
    using namespace vessel_pc_detail;
    if(cells.size()!=layout.size()/2||!std::isfinite(dt)||dt<=0.)
        throw std::invalid_argument("invalid vessel preconditioner state or timestep");
    std::vector<VesselBlockRow> rows(cells.size());std::vector<double> speeds;
    speeds.reserve(layout.blocks().size());std::size_t start=0;
    const Block identity{1.,0.,0.,1.};
    for(const auto& b:layout.blocks()){
        double s=0.;
        auto wave=[](FrozenVesselCell x){return std::abs(x.velocity)+x.waveSpeed;};
        for(std::size_t j=0;j<b.cells;++j){
            const auto x=cells[start+j];
            if(!std::isfinite(x.area)||x.area<=0.||!std::isfinite(x.velocity)||
               !std::isfinite(x.waveSpeed)||x.waveSpeed<=std::abs(x.velocity)||
               !std::isfinite(x.friction)||x.friction>0.||!std::isfinite(wave(x)))
                throw std::invalid_argument("invalid frozen vessel cell");
            s=std::max(s,wave(x));
        }
        speeds.push_back(s);
        const auto flux=[&](FrozenVesselCell x){return Block{0.,s,
            (x.waveSpeed-x.velocity)*((x.waveSpeed+x.velocity)/s),2.*x.velocity};};
        const double lambda=dt/b.dx;
        for(std::size_t j=0;j<b.cells;++j){
            const auto x=cells[start+j];
            const double left=j?std::max(wave(x),wave(cells[start+j-1])):wave(x);
            const double right=j+1<b.cells?std::max(wave(x),wave(cells[start+j+1])):wave(x);
            auto& r=rows[start+j];
            r.diagonal=(1.+.5*lambda*(left+right))*identity;
            r.diagonal.c+=dt*(x.friction/x.area)*(x.velocity/s);
            r.diagonal.d-=dt*(x.friction/x.area);
            if(j)r.lower=(-.5*lambda)*(flux(cells[start+j-1])+left*identity);
            if(j+1<b.cells)r.upper=(.5*lambda)*(flux(cells[start+j+1])-right*identity);
        }
        start+=b.cells;
    }
    return VesselBlockTridiagonal(layout,rows,speeds);
}
} // namespace eon::cardio1d
