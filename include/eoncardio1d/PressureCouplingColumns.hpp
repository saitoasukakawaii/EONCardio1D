#pragma once
#include "CoupledSchur.hpp"
#include <map>

namespace eon::cardio1d {
// Local pressure-controlled terminal columns in physical SI units.
// The RHS rows already contain the native finite-volume sign and dx.
struct PressurePortCellColumn {std::size_t column;double dOutflow;};
struct PressurePortLinearization {
    std::size_t areaRow,flowRow;
    double dRhsArea,dRhsFlow,dOutflow; // per Pa of commanded pressure
    std::vector<PressurePortCellColumn> cells; // dQout/d(A,Q)
};
struct PressureBindingIndices {std::size_t pressure,volume;};
struct PressureCouplingBlocks {SparseCouplingBlock b,c;schur_detail::Mat d;};
// Assemble BE cross blocks: B=-dt*L_p*pressureScale,
// C=-flowScale*Q_u, D=D0-flowScale*Q_p*pressureScale.
// Shared storage nodes and multiple ports on a cell add, not overwrite.
inline PressureCouplingBlocks assemblePressureCoupling(std::size_t n1,std::size_t n0,double dt,
    double pressureScale,double flowScale,const std::vector<PressurePortLinearization>& ports,
    const std::vector<PressureBindingIndices>& bindings,schur_detail::Mat d){
    if(!n1||!n0||!std::isfinite(dt)||dt<=0.||!std::isfinite(pressureScale)||pressureScale<=0.||
       !std::isfinite(flowScale)||flowScale<=0.||ports.size()!=bindings.size()||d.size()!=n0)
        throw std::invalid_argument("invalid pressure coupling shape or scale");
    for(const auto& row:d)schur_detail::check(row,n0);
    using Index=std::pair<std::size_t,std::size_t>;
    std::map<Index,double> b,c;
    const auto add=[](auto& a,Index index,double value){
        if(!std::isfinite(value))throw std::invalid_argument("nonfinite pressure coupling entry");
        auto& v=a[index];v+=value;
        if(!std::isfinite(v))throw std::runtime_error("overflowing pressure coupling sum");
    };
    for(std::size_t j=0;j<ports.size();++j){
        const auto& p=ports[j];const auto k=bindings[j];
        if(p.areaRow>=n1||p.flowRow>=n1||p.areaRow==p.flowRow||k.pressure>=n0||k.volume>=n0)
            throw std::invalid_argument("invalid pressure coupling index");
        add(b,{p.areaRow,k.pressure},-dt*pressureScale*p.dRhsArea);
        add(b,{p.flowRow,k.pressure},-dt*pressureScale*p.dRhsFlow);
        d[k.volume][k.pressure]-=flowScale*pressureScale*p.dOutflow;
        if(!std::isfinite(d[k.volume][k.pressure]))throw std::runtime_error("nonfinite pressure feedback");
        for(const auto& q:p.cells){
            if(q.column>=n1)throw std::invalid_argument("invalid endpoint column index");
            add(c,{k.volume,q.column},-flowScale*q.dOutflow);
        }
    }
    const auto sparse=[](const auto& a){std::vector<SchurEntry> entries;entries.reserve(a.size());
        for(const auto& [k,v]:a)if(v!=0.)entries.push_back({k.first,k.second,v});
        return entries;};
    return {SparseCouplingBlock(n1,n0,sparse(b)),SparseCouplingBlock(n0,n1,sparse(c)),std::move(d)};
}
} // namespace eon::cardio1d
