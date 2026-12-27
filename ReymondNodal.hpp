#pragma once

// D. Campos Arias (Ghent University, 2021), section 2.10, Eqs. 2.31–36.
// Order within a segment is Q0, P1, Q1, ... , P(M-1), Q(M-1), QM.
// Linearize the two boundary pressures as independent port conditions,
// keeping one right-hand side per perturbation plus the residual.
#include "eoncardio1d/ReymondFlow.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d::reymond::nodal {
using std::size_t;

// These positive weights integrate the one-sided and centered differences
// to Q_M-Q_0 exactly. M >= 4. The composite trapezoidal rule does not.
inline double weight(size_t i, size_t m) {
    const auto d=std::min(i,m-i);
    return d==0 ? .25 : d==1 ? 1.25 : 1.;
}

struct Response {
    double offset=0., left=0., right=0.;
    double operator()(double l, double r) const { return offset+left*l+right*r; }
    void subtract(double factor, const Response& v) {
        offset-=factor*v.offset;
        left-=factor*v.left;
        right-=factor*v.right;
    }
};

class Band {
    static constexpr size_t width=4;
    struct Row {
        std::array<double,2*width+1> a{};
        Response b;
    };
    std::vector<Row> row;
public:
    explicit Band(size_t intervals) : row(2*intervals) {
        if (intervals<4) throw std::invalid_argument("Reymond nodal requires at least five stations");
    }
    void clear() { std::fill(row.begin(),row.end(),Row{}); }
    void add(size_t i, size_t j, double value) {
        row[i].a[j+width-i]+=value;
    }
    Response& rhs(size_t i) { return row[i].b; }
    const Response& solution(size_t i) const { return row[i].b; }

    // End continuity rows have opposite outward normal signs. Only the
    // assembled nodal pressure system, not this local block, is expected
    // to have positive pivots.
    void solve() {
        const size_t n=row.size();
        for (size_t i=0; i<n; ++i) {
            auto& pivot=row[i];
            const double inv=1./pivot.a[width];
            if (!std::isfinite(inv) || inv==0.)
                throw std::domain_error("singular Reymond nodal segment");
            const auto end=std::min(n,i+1+width);
            pivot.b.offset*=inv;
            pivot.b.left*=inv;
            pivot.b.right*=inv;
            for (size_t j=i+1; j<end; ++j) pivot.a[width+j-i]*=inv;
            for (size_t k=i+1; k<end; ++k) {
                auto& down=row[k];
                const double factor=down.a[width+i-k];
                if (factor==0.) continue;
                for (size_t j=i+1; j<end; ++j)
                    down.a[width+j-k]-=factor*pivot.a[width+j-i];
                down.b.subtract(factor,pivot.b);
            }
        }
        for (size_t i=n; i-->0;) {
            auto& x=row[i];
            const auto end=std::min(n,i+1+width);
            for (size_t j=i+1; j<end; ++j) x.b.subtract(x.a[width+j-i],row[j].b);
            if (!std::isfinite(x.b.offset) || !std::isfinite(x.b.left) || !std::isfinite(x.b.right))
                throw std::domain_error("nonfinite Reymond nodal response");
        }
    }
};

struct Block {
    size_t start, m;
    double dx;
    Band band;
    std::vector<double> previous, flow;
    std::vector<Flux> flux;
    Block(size_t first, size_t count, double spacing, double initial)
        : start(first), m(count), dx(spacing), band(m), previous(m+1,initial),
          flow(m+1,initial), flux(m+1) {}
    size_t q(size_t i) const { return i==m ? 2*i-1 : 2*i; }
    size_t p(size_t i) const { return 2*i-1; } // interior only
    const Response& inlet() const { return band.solution(0); }
    const Response& outlet() const { return band.solution(q(m)); }

    // Return dx*dQ/dx. Differentiate the local stencil into the same row.
    double divergence(size_t i, size_t r) {
        if (i==0) {
            band.add(r,q(0),-1.5);
            band.add(r,q(1),2.);
            band.add(r,q(2),-.5);
            return 1.5*(flow[1]-flow[0])-.5*(flow[2]-flow[1]);
        }
        if (i==m) {
            band.add(r,q(m),1.5);
            band.add(r,q(m-1),-2.);
            band.add(r,q(m-2),.5);
            return 1.5*(flow[m]-flow[m-1])-.5*(flow[m-1]-flow[m-2]);
        }
        band.add(r,q(i-1),-.5);
        band.add(r,q(i+1),.5);
        return .5*(flow[i+1]-flow[i-1]);
    }
};

} // namespace eon::cardio1d::reymond::nodal
