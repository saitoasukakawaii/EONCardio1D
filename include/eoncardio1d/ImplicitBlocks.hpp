#pragma once
#include "NetworkResidual.hpp"

namespace eon::cardio1d {
// Baseline local cell block Jacobi, NOT the full vessel-block Jacobian.
// A frozen first-order Rusanov diagonal plus local momentum friction.
struct CellJacobiEntry {std::size_t area,flow;double aa,qa,qq;};
class CellBlockJacobi {
    std::size_t size_;
    std::vector<CellJacobiEntry> blocks_;
public:
    CellBlockJacobi(const CellResidualLayout& layout,std::vector<CellJacobiEntry> blocks):
        size_(layout.size()),blocks_(std::move(blocks)){
        if(blocks_.size()!=size_/2)throw std::invalid_argument("cell block count");
        std::size_t k=0;
        for(const auto& v:layout.blocks())for(std::size_t j=0;j<v.cells;++j){
            const auto& b=blocks_[k++];
            if(b.area!=v.areaOffset+j||b.flow!=v.flowOffset+j||
               !std::isfinite(b.aa)||b.aa<=0.||!std::isfinite(b.qq)||b.qq<=0.||!std::isfinite(b.qa))
                throw std::invalid_argument("invalid cell Jacobi block");
        }
    }
    std::vector<double> apply(std::span<const double> rhs)const{
        if(rhs.size()!=size_)throw std::invalid_argument("cell preconditioner shape");
        std::vector<double> out(size_);
        for(const auto& b:blocks_){
            out[b.area]=rhs[b.area]/b.aa;
            out[b.flow]=(rhs[b.flow]-b.qa*out[b.area])/b.qq;
            if(!std::isfinite(out[b.area])||!std::isfinite(out[b.flow]))
                throw std::runtime_error("nonfinite cell block inverse");
        }
        return out;
    }
};
} // namespace eon::cardio1d
