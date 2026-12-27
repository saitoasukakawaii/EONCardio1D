#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace eon::cardio1d {
// Stable vessel order follows the native configuration, never a scheduling bin.
// Each vessel owns an area block followed by an axial volumetric-flow block.
struct CellResidualBlock {
    std::string label;
    std::size_t cells;
    double dx;
    std::size_t areaOffset=0,flowOffset=0;
};
class CellResidualLayout {
    std::vector<CellResidualBlock> blocks_;
    std::size_t size_=0;
public:
    explicit CellResidualLayout(std::vector<CellResidualBlock> blocks):blocks_(std::move(blocks)) {
        if(blocks_.empty())throw std::invalid_argument("empty cell residual layout");
        std::set<std::string> labels;
        for(auto& b:blocks_){
            if(b.label.empty()||!labels.insert(b.label).second||!b.cells||!std::isfinite(b.dx)||b.dx<=0.||
               b.cells>(std::numeric_limits<std::size_t>::max()-size_)/2)
                throw std::invalid_argument("invalid cell residual block");
            b.areaOffset=size_;b.flowOffset=size_+b.cells;size_+=2*b.cells;
        }
    }
    const std::vector<CellResidualBlock>& blocks()const noexcept{return blocks_;}
    std::size_t size()const noexcept{return size_;}
    void validateVector(std::span<const double> x)const{
        if(x.size()!=size_)throw std::invalid_argument("cell residual vector shape mismatch");
        for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("nonfinite cell residual vector");
    }
    // FixedFieldStep groups every vessel's areas before any axial flows.
    // This permutation also applies to signed directions and residuals.
    std::vector<double> toFixedFields(std::span<const double> x) const {
        validateVector(x);
        std::vector<double> y(size_);
        for(const auto& b:blocks_){
            const auto start=b.areaOffset/2;
            std::copy_n(x.begin()+b.areaOffset,b.cells,y.begin()+start);
            std::copy_n(x.begin()+b.flowOffset,b.cells,y.begin()+size_/2+start);
        }
        return y;
    }
    std::vector<double> fromFixedFields(std::span<const double> x) const {
        validateVector(x);
        std::vector<double> y(size_);
        for(const auto& b:blocks_){
            const auto start=b.areaOffset/2;
            std::copy_n(x.begin()+start,b.cells,y.begin()+b.areaOffset);
            std::copy_n(x.begin()+size_/2+start,b.cells,y.begin()+b.flowOffset);
        }
        return y;
    }
    void validateState(std::span<const double> x)const{
        validateVector(x);
        for(const auto& b:blocks_)for(std::size_t j=0;j<b.cells;++j)
            if(x[b.areaOffset+j]<=0.)throw std::invalid_argument("nonpositive cell area");
    }
};
struct SpatialMassBalance {
    double inventoryRate=0.,outwardFlow=0.,defect=0.,scale=0.; // m^3/s
};
// Independent finite-volume ledger: sum dx*dA/dt + sum outward port Q.
inline SpatialMassBalance spatialMassBalance(const CellResidualLayout& layout,
    std::span<const double> rhs,std::span<const double> outward) {
    layout.validateVector(rhs);
    long double inventory=0.,boundary=0.,scale=0.;
    for(const auto& b:layout.blocks())for(std::size_t j=0;j<b.cells;++j){
        const long double term=static_cast<long double>(b.dx)*rhs[b.areaOffset+j];
        inventory+=term;scale+=std::abs(term);
    }
    for(double q:outward){
        if(!std::isfinite(q))throw std::invalid_argument("nonfinite outward flow");
        boundary+=q;scale+=std::abs(q);
    }
    SpatialMassBalance result{static_cast<double>(inventory),static_cast<double>(boundary),
                              static_cast<double>(inventory+boundary),static_cast<double>(scale)};
    if(!std::isfinite(result.inventoryRate)||!std::isfinite(result.outwardFlow)||
       !std::isfinite(result.defect)||!std::isfinite(result.scale))
        throw std::runtime_error("overflowing spatial mass ledger");
    return result;
}
// Backward-Euler equation in SI cell variables. rhs=L(candidate), not
// a finite difference of a time-advanced explicit state. No CFL promise.
inline std::vector<double> backwardEulerCellResidual(const CellResidualLayout& layout,
    std::span<const double> candidate,std::span<const double> previous,
    std::span<const double> rhs,double dt) {
    layout.validateState(candidate);layout.validateState(previous);layout.validateVector(rhs);
    if(!std::isfinite(dt)||dt<=0.)throw std::invalid_argument("invalid residual timestep");
    std::vector<double> r(layout.size());
    for(std::size_t j=0;j<r.size();++j){
        r[j]=(candidate[j]-previous[j])-dt*rhs[j];
        if(!std::isfinite(r[j]))throw std::runtime_error("overflowing backward Euler residual");
    }
    return r;
}
// MONO-07: fixed previous state and timestep. This is the derivative of
// the backward-Euler equation, not an implicit accepted-state update.
inline std::vector<double> backwardEulerCellDirection(const CellResidualLayout& layout,
    std::span<const double> direction,std::span<const double> rhsDirection,double dt){
    layout.validateVector(direction);layout.validateVector(rhsDirection);
    if(!std::isfinite(dt)||dt<=0.)throw std::invalid_argument("invalid residual timestep");
    std::vector<double> out(layout.size());
    for(std::size_t j=0;j<out.size();++j)out[j]=direction[j]-dt*rhsDirection[j];
    layout.validateVector(out);return out;
}
} // namespace eon::cardio1d
