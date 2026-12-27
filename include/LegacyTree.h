#pragma once
#include "ConfigValue.h"
#include <algorithm>
#include <array>
#include <map>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <string>

// Both daughter factors must strictly contract. Bound recursion and the
// quadratic Fortran cache as in micro::Tree, even for a factor near one.
inline int getMaxGen(double root, double rmin, double factor) {
    if (!(root > rmin && rmin > 0. && std::isfinite(root)))
        throw std::invalid_argument("structured tree requires 0 < rmin < distal radius in m");
    if (!(factor > 0. && factor < 1.))
        throw std::invalid_argument("structured tree requires 0 < alpha,beta < 1");
    int depth = 0;
    while (root > rmin) {
        if (++depth > 512) throw std::invalid_argument("structured tree exceeds 512 generations");
        root *= factor;
    }
    return depth;
}

// Owned only during one network initialization. Pressure offsets and
// pressure histories are vessel-specific and never enter this cache.
struct LegacyTreeCache {
    using Key = std::array<double,12>;
    struct Kernel { std::vector<double> yy, spectrum; };
    std::map<Key,Kernel> kernels;
};

struct LegacyTreeParameters {
    double alpha, beta, rmin, fa1, fa2, fa3, trmrst, pout;
    int generations;
    LegacyTreeParameters(const YAML::Node& n, double root, const std::string& name) {
        const auto read = [&](const char* key, double fallback) {
            const auto x = configValue(n, key, fallback, name);
            if (!std::isfinite(x)) throw std::invalid_argument(std::string("nonfinite ") + key);
            return x;
        };
        const bool direct = n["alpha"] || n["beta"];
        if ((direct && (!n["alpha"] || !n["beta"] || n["asym"] || n["expo"])) ||
            (n["asym"].IsDefined() != n["expo"].IsDefined()))
            throw std::invalid_argument("specify one complete pair of alpha/beta or asym/expo");
        if (direct) {
            alpha = read("alpha", 0.);
            beta = read("beta", 0.);
        } else {
            const double asym = read("asym", .4048), expo = read("expo", 2.7);
            if (!(asym > 0. && asym <= 1. && expo > 0.))
                throw std::invalid_argument("expected 0 < asym <= 1 and expo > 0");
            beta = std::pow(1. + std::pow(asym, expo/2.), -1./expo);
            alpha = std::sqrt(asym)*beta;
        }
        rmin = read("rmin", .0003);
        generations = std::max(getMaxGen(root, rmin, alpha), getMaxGen(root, rmin, beta));
        fa1 = read("fa1", 1.89e6);
        fa2 = read("fa2", -1834.);
        fa3 = read("fa3", 3.53e5);
        // Monotone wall law, including daughters just below the cutoff.
        for (double r : {rmin*std::min(alpha,beta), root}) {
            const double stiffness = fa1*std::exp(fa2*r)+fa3;
            if (!(stiffness > 0.) || !std::isfinite(stiffness*10.))
                throw std::invalid_argument("invalid structured-tree stiffness fa1,fa2,fa3");
        }
        trmrst = read("trmrst", 0.);  // legacy cgs, dyn s / cm^5
        if (trmrst < 0.) throw std::invalid_argument("trmrst must be nonnegative");
        pout = read("Pout", 0.);
    }
};
