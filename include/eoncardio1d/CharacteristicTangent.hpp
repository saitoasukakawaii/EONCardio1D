#pragma once

#include "CharacteristicReconstruction.hpp"

namespace eon::cardio1d::characteristic {

// Retain branch information only for candidates that reach the final
// increment. Inactive equal bounds are common in a smooth monotone stencil.
// At an active tie either take the true one-sided directional derivative,
// or freeze the first operand for every vector of the same Newton solve.
template<bool Freeze>
struct Active {
    double v, d;
    bool constant=true, smooth=true, unique=true;
    Active(double x):v(x),d(0.) {}
    Active(double x, double dx):v(x),d(dx),constant(false) {}

    static Active minimum(Active a, Active b) {
        if (a.v < b.v) return a;
        if (b.v < a.v) return b;
        if (a.constant && b.constant) return a;
        Active out = !Freeze && b.d<a.d ? b : a;
        out.constant=false;
        out.smooth=false;
        out.unique=a.unique && b.unique && a.d==b.d;
        return out;
    }

    static Active combine(double x, double dx, Active a, Active b) {
        Active out(x,dx);
        out.constant=a.constant && b.constant;
        out.smooth=a.smooth && b.smooth;
        out.unique=a.unique && b.unique;
        return out;
    }
    friend Active operator+(Active a, Active b) {
        return combine(a.v+b.v,a.d+b.d,a,b);
    }
    friend Active operator-(Active a, Active b) {
        return combine(a.v-b.v,a.d-b.d,a,b);
    }
    friend Active operator-(Active a) {
        a.v=-a.v; a.d=-a.d;
        return a;
    }
    friend Active operator*(Active a, Active b) {
        return combine(a.v*b.v,a.d*b.v+a.v*b.d,a,b);
    }
    friend Active operator/(Active a, Active b) {
        const double v=a.v/b.v;
        return combine(v,(a.d-v*b.d)/b.v,a,b);
    }
};

template<class Scalar>
struct Gradient {
    Scalar field, flow;
    bool smooth, unique;
};

// The input wave, area, velocity and local step carry their derivatives.
// In particular a CFL-limited time step changes the swept interval itself.
template<class Scalar, class Field, class Flow>
inline Gradient<Scalar> differentiate(std::size_t i, std::size_t cells, double dx,
    Scalar velocity, Scalar wave, Scalar areaPerField, Scalar dtOverDx,
    Field field, Flow flow, bool freeze) {
    const auto compute = [&]<bool Frozen>() {
        using A = Active<Frozen>;
        const auto variable = [](Scalar s) { return A(s.v,s.d); };
        const auto d = project(i,cells,variable(velocity),variable(wave),
            variable(areaPerField),variable(dtOverDx),[&](std::size_t j) {
                return Increments<A>{variable(field(j)-field(j-1)),variable(flow(j)-flow(j-1))};
            });
        return Gradient<Scalar>{Scalar(d.field.v,d.field.d)/dx,Scalar(d.flow.v,d.flow.d)/dx,
            d.field.smooth && d.flow.smooth,d.field.unique && d.flow.unique};
    };
    return freeze ? compute.template operator()<true>() : compute.template operator()<false>();
}

} // namespace eon::cardio1d::characteristic
