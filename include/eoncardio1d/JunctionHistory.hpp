#pragma once
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace eon::cardio1d {
// Only the stenosis inertial flow is mutable today. Never read Qold from
// a stateless NetNode: the legacy node type leaves that member uninitialized.
struct JunctionHistoryEntry {
    std::size_t node; // one-based index in immutable topology
    double flow;      // signed axial flow, m^3/s
    bool operator==(const JunctionHistoryEntry&) const = default;
};

class JunctionHistory {
    std::vector<JunctionHistoryEntry> values_;
public:
    const auto& entries() const noexcept { return values_; }
    bool empty() const noexcept { return values_.empty(); }
    int checkpointVersion() const noexcept { return empty()?1:2; }

    template<class Node>
    static JunctionHistory capture(const std::vector<Node>& nodes) {
        JunctionHistory result;
        for(std::size_t k=0;k<nodes.size();++k) {
            if(nodes[k].boundaryType!=Node::STENOSIS)continue;
            const double q=nodes[k].Qold;
            if(!std::isfinite(q))throw std::runtime_error("nonfinite stenosis history");
            result.values_.push_back({k+1,q});
        }
        return result;
    }

    // Validate the complete stateful layout before any write. Restore is
    // allocation-free and noexcept, so rollback can remain noexcept as well.
    template<class Node>
    bool restore(std::vector<Node>& nodes) const noexcept {
        std::size_t j=0;
        for(std::size_t k=0;k<nodes.size();++k) {
            if(nodes[k].boundaryType!=Node::STENOSIS)continue;
            if(j>=values_.size()||values_[j].node!=k+1||!std::isfinite(values_[j].flow))return false;
            ++j;
        }
        if(j!=values_.size())return false;
        for(const auto& e:values_)nodes[e.node-1].Qold=e.flow;
        return true;
    }

    // Version 1 has no history section. Version 2 appends this explicit
    // section after the vessel fields. Caller uses the classic locale.
    void write(std::ostream& out) const {
        if(empty())return;
        out<<"STENOSIS "<<values_.size()<<' ';
        out<<std::defaultfloat<<std::setprecision(std::numeric_limits<double>::max_digits10);
        for(const auto& e:values_)out<<e.node<<' '<<e.flow<<' ';
        if(!out)throw std::runtime_error("cannot write junction history");
    }

    // Read against a trusted topology layout, without allocating from the
    // supplied count or applying any partial parsed state to live nodes.
    static JunctionHistory read(std::istream& in,const JunctionHistory& layout) {
        std::string tag;std::size_t count=0;
        if(layout.empty()||!(in>>tag>>count)||tag!="STENOSIS"||count!=layout.values_.size())
            throw std::invalid_argument("invalid junction history section");
        JunctionHistory result=layout;
        for(auto& e:result.values_) {
            std::size_t id=0;double q=0.;
            if(!(in>>id>>q)||id!=e.node||!std::isfinite(q))
                throw std::invalid_argument("invalid stenosis history record");
            e.flow=q;
        }
        return result;
    }
};
} // namespace eon::cardio1d
