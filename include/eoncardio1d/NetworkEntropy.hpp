#pragma once
#include "ShockPredictor.hpp"
#include "ShockBalance.hpp"

namespace eon::cardio1d::shockfv {

// Linearize (Q,H) -> (A,Q) in a common local wall law. This removes
// stationary geometry gradients from the high-order stencil.
inline U headTrace(std::span<const U> v, std::span<const Law> m, int i, int side, Space space) {
    if (space == Space::constant || i == 0 || i + 1 == int(v.size()))
        return v[i];
    const int n = usesWeno(space) && i >= 2 && i + 2 < int(v.size()) ? 2 : 1;
    const auto b = v[i];
    const auto law = m[i];
    const double u = b.u(), c = law.c(b.a), gap = c * c - u * u;
    if (std::abs(gap) < 1.e-4 * c * c)
        return b;
    std::array<U, 5> local{};
    std::array<Law, 5> common{};
    for (int j = -n; j <= n; ++j) {
        const U r = v[i + j];
        common[j + n] = law;
        if (m[i + j] == law)
            local[j + n] = r;
        else {
            const double x = b.a + (b.a * (m[i + j].head(r) - law.head(b)) - u * (r.q - b.q)) / gap;
            if (!(x > 0 && std::isfinite(x)))
                return b;
            local[j + n] = {x, r.q};
        }
    }
    return reconstruct(std::span(local).first(2 * n + 1), std::span(common).first(2 * n + 1), n, side, space)
        .v;
}

// Mechanical entropy relative to the material's A0. The pressure offset
// must not be dropped when A0 or external pressure changes across a face.
inline double mechanical(U u, const Law &m) {
    return m.rho * energy(u, m) + m.pe * (u.a - m.a0);
}
inline double power(U u, const Law &m) {
    return m.rho * u.q * m.head(u);
}

struct NetworkGuard {
    std::vector<U> low;
    long double supply = 0.;
    double prepare(int stage, std::span<const U> start, std::span<const Law> m, const Pair &left,
                   const Pair &right, U l, U r, double dt, double dx) {
        const auto v = stage ? std::span<const U>(low) : start;
        double speed = std::max(left.speed, right.speed);
        U previous = left.r;
        std::vector<U> next(v.size());
        for (std::size_t i = 0; i < v.size(); ++i) {
            const auto f =
                i + 1 == v.size() ? right : numerical(v[i], v[i + 1], m[i], m[i + 1], Flux::godunov);
            speed = std::max({speed, m[i].radius(v[i]), f.speed});
            U step = v[i] + (dt / dx) * (previous - f.l);
            if (!valid(step))
                throw std::domain_error("network reference lost positivity");
            next[i] = stage ? .5 * (step + start[i]) : step;
            previous = f.r;
        }
        low.swap(next);
        supply += .5 * dt * (power(l, m.front()) - power(r, m.back()));
        return speed;
    }
};
} // namespace eon::cardio1d::shockfv
