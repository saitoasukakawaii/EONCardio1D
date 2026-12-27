#pragma once

#include "ConfigValue.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace eon::cardio1d::detail {
using std::size_t;

struct PressureInput {
    std::string family;
    void keys(const YAML::Node& section, const std::string& name,
              std::initializer_list<std::string_view> allowed) const {
        if (!section.IsMap()) throw std::invalid_argument(family+" expected mapping for "+name);
        std::set<std::string> seen;
        for (auto item : section) {
            const auto key=item.first.as<std::string>();
            if (std::find(allowed.begin(),allowed.end(),key)==allowed.end())
                throw std::invalid_argument(family+" unsupported key "+name+"."+key);
            if (!seen.insert(key).second)
                throw std::invalid_argument(family+" duplicate key "+name+"."+key);
        }
    }

    int count(const YAML::Node& s, const char* key, int fallback, int limit) const {
        const auto n=configValue<int>(s,key,fallback,"solver");
        if (n<1 || n>limit) throw std::invalid_argument(family+" out of range "+key);
        return n;
    }

    std::vector<double> periodic(const YAML::Node& data, int steps) const {
        if (!data.IsSequence() || data.size()<2)
            throw std::invalid_argument(family+" drive requires [phase, value] pairs");
        std::vector<std::pair<double,double>> knots;
        for (const auto& row : data) {
            if (!row.IsSequence() || row.size()!=2)
                throw std::invalid_argument(family+" expected an drive pair");
            const double t=row[0].as<double>(), q=row[1].as<double>();
            if (!std::isfinite(t) || !std::isfinite(q) || (!knots.empty() && t<=knots.back().first))
                throw std::invalid_argument(family+" requires finite drive with strictly increasing phases");
            knots.emplace_back(t,q);
        }
        if (knots.front().first!=0. || knots.back().first!=1. || knots.front().second!=knots.back().second)
            throw std::invalid_argument(family+" drive must span phases 0 to 1 with equal endpoint values");
        std::vector<double> q;
        size_t j=1;
        for (int k=0; k<=steps; ++k) {
            const double t=double(k)/steps;
            while (t>knots[j].first) ++j;
            const auto [x,a]=knots[j-1];
            const auto [y,b]=knots[j];
            q.push_back(std::lerp(a,b,(t-x)/(y-x)));
        }
        return q;
    }
};

inline std::ofstream output(const std::filesystem::path& dir, const char* name) {
    std::ofstream out;
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out.open(dir/name);
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    return out;
}

struct CycleNorm {
    long double diff=0., ref=0.;
    void add(long double old, long double current) {
        diff+=(old-current)*(old-current);
        ref+=old*old;
    }
    double value(long double minimumEnergy=0.) const {
        if (diff==0.) return 0.;
        const auto denominator=std::max(ref,minimumEnergy);
        if (denominator==0.) return std::numeric_limits<double>::infinity();
        return std::sqrt(diff/denominator);
    }
};

} // namespace eon::cardio1d::detail
