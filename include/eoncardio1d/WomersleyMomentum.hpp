#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

namespace eon::cardio1d::womersley {

// Inverse Womersley solution for a prescribed cross-section mean U.
// Retain the original 32 poles and two tail nodes for reproducing runs
// that used Womersley momentum with quasi-steady friction.
inline constexpr std::array momentumPoles{
    26.374616427163392, 70.84999891909585, 135.02070886597042, 218.92018914566341,
    322.55511629254477, 445.92756453733324, 589.0383517134527, 751.8878538101127,
    934.4762634886999, 1136.803687815795, 1358.8701901714992, 1600.675810025562,
    1862.2205730020423, 2143.5044963254404, 2444.5275919213946, 2765.289868259401,
    3105.7913314888888, 3466.0319861622406, 3846.011835707928, 4245.730882747808,
    4665.189129314615, 5104.386577003977, 5563.323227082547, 6041.999080566183,
    6540.414138277254, 7058.568400887246, 7596.461868948804, 8154.094542920114,
    8731.466423183627, 9328.57751006061, 9945.427803822517, 10582.01730469999,
    14725.176000413934, 94511.44985359345
};
using Modes = std::array<double, momentumPoles.size()>;
inline constexpr auto momentumWeights = [] {
    Modes w{};
    for (std::size_t j = 0; j < w.size()-2; ++j) w[j] = 4.0/momentumPoles[j];
    w[w.size()-2] = 0.004245104073533498;
    w.back() = 0.007944388094790658;
    return w;
}();

// Wall gradients weight fast modes more strongly than momentum does.
// Keep the first 10 squared J2 roots exactly, then use six-point Gaussian
// quadrature of sum (4/p) delta_{1/p} on each of the root-index ranges
// 11..27, 28..75, 76..235 and 236..infinity. Both moments use this rule.
struct Node { double pole, weight; };
inline constexpr Node tail[] = {
    {1359.36831130572, 0.002976585472146619},
    {1625.8160993378267, 0.0031142071506256004},
    {2067.2733346619366, 0.004064040350324605},
    {2921.7869303484476, 0.0047077090717875135},
    {4533.23217584644, 0.004361988168063123},
    {6876.934250067726, 0.0024659699059643835},
    {8218.238164302124, 0.0006796111181938831},
    {9457.46118330172, 0.0012550583168888826},
    {12153.469585432977, 0.001803831233687483},
    {17733.21396648216, 0.0021203922611278104},
    {29220.56825969938, 0.0020106666035282997},
    {48390.206709966966, 0.0011623322362778431},
    {59366.03696509656, 0.0002238236137529794},
    {68405.98389122645, 0.0004886328784924294},
    {89213.74967932203, 0.0007115668779136695},
    {134392.21563557413, 0.0008490507745610795},
    {236797.22677598274, 0.0008280624104814785},
    {439841.4500713742, 0.0004986204085787694},
    {571838.0733039385, 8.109701884439582e-05},
    {674040.9168156459, 0.0001834468803041718},
    {929539.9484498525, 0.0002745848786767573},
    {1597329.0509861356, 0.00034849318980382447},
    {4072336.0984322885, 0.0004005091546915353},
    {35131867.938706264, 0.0004273611490742665}
};
inline constexpr auto poles = [] {
    auto p = momentumPoles;
    for (std::size_t j=10; j<p.size(); ++j) p[j]=tail[j-10].pole;
    return p;
}();
inline constexpr auto weights = [] {
    auto w = momentumWeights;
    for (std::size_t j=10; j<w.size(); ++j) w[j]=tail[j-10].weight;
    return w;
}();
inline constexpr auto shearWeights = [] {
    Modes b{};
    for (std::size_t j=0; j<b.size(); ++j) b[j]=0.5*poles[j]*weights[j];
    return b;
}();

// Integrated wall response g = steady*U + sum b_j*(U-w_j).
// For a noncircular section the perimeter-mean shear is mu*g/(R*eta).
// The circular momentum-variance model below is independent of this input.
class WallSpectrum {
public:
    constexpr WallSpectrum() = default;
    WallSpectrum(double resistanceRatio, double perimeterRatio, std::span<const Node> modes)
        : steady_(4.*resistanceRatio), eta_(perimeterRatio), size_(modes.size()) {
        if (!(steady_>=4.) || !std::isfinite(steady_) || !(eta_>=1.) || !std::isfinite(eta_) ||
            size_==0 || size_>rates_.size())
            throw std::invalid_argument("invalid wall kernel shape factors or mode count");
        double last=0., total=steady_;
        for (std::size_t j=0; j<size_; ++j) {
            const auto [p,b]=modes[j];
            total+=b;
            if (!(p>last) || !(b>0.) || !std::isfinite(p) || !std::isfinite(total))
                throw std::invalid_argument("wall kernel needs increasing positive rates and positive weights");
            rates_[j]=last=p;
            gains_[j]=b;
        }
    }
    double steady() const { return steady_; }
    double perimeterRatio() const { return eta_; }
    std::size_t size() const { return size_; }
    double rate(std::size_t j) const { return rates_[j]; }
    double gain(std::size_t j) const { return gains_[j]; }
private:
    double steady_=4., eta_=1.;
    std::size_t size_=poles.size();
    Modes rates_=poles, gains_=shearWeights;
};
inline constexpr WallSpectrum circularWall{};

// For x=dt*nu*p/R0^2 the modal increment is decay*(U0-w0)+ramp*dU.
// The exact time-average of U-w is lag*(U0-w0)+slope*dU.
struct Ramp {
    double decay, ramp, lag, slope;
    explicit Ramp(double x) {
        decay = -std::expm1(-x);
        if (x < 1.e-3) {
            slope = 0.5-x*(1./6.-x*(1./24.-x/120.));
            ramp = x*slope;
            lag = 1.-ramp;
        } else {
            lag = decay/x;
            ramp = 1.-lag;
            slope = ramp/x;
        }
    }
};

struct History {
    Modes velocity{};
    bool unsteadyWall = true;

    double variance() const {
        const auto& w = unsteadyWall ? weights : momentumWeights;
        double d = 0;
        for (std::size_t j = 0; j < velocity.size(); ++j)
            d += w[j]*velocity[j]*velocity[j];
        return d;
    }

    // Integrated wall response. For the circle the frequency gain is
    // z*I1(z)/I2(z) = 4 + 2*sum z^2/(z^2+p).
    double shearVelocity(double u, const WallSpectrum& wall=circularWall) const {
        if (!unsteadyWall) throw std::logic_error("wall shear requires the unsteady spectrum");
        double g=wall.steady()*u;
        for (std::size_t j=0; j<wall.size(); ++j)
            g += wall.gain(j)*(u-velocity[j]);
        return g;
    }

    // Exact convolution for a linear ramp in U. The dimensionless step
    // is dt*nu/R0^2. No explicit diffusion step or division by flow.
    History advanced(double u0, double u1, double step) const {
        History next;
        next.unsteadyWall = unsteadyWall;
        const auto& rates = unsteadyWall ? poles : momentumPoles;
        for (std::size_t j = 0; j < velocity.size(); ++j) {
            const Ramp k(rates[j]*step);
            next.velocity[j] = velocity[j] + k.decay*(u0-velocity[j]) + k.ramp*(u1-u0);
        }
        return next;
    }
};

// Integrate friction along a linear velocity ramp. Its time average is
// B+C*dU. Eliminate dU locally so even the fastest modes are implicit.
// The dimensionless step uses the reference area; the velocity update
// uses the actual end area. impulse = 2*pi*nu*dt has dimensions of area.
struct WallStep {
    History next;
    double meanShearVelocity;
    WallStep(const History& old, double u0, double endArea, double dA,
             double freeDQ, double step, double impulse, const WallSpectrum& wall=circularWall) {
        if (!old.unsteadyWall || !(endArea>0.) || !(step>0.) || !(impulse>0.))
            throw std::domain_error("invalid Womersley wall step");
        Modes ramp;
        double b=wall.steady()*u0, c=.5*wall.steady();
        for (std::size_t j=0; j<wall.size(); ++j) {
            const Ramp k(wall.rate(j)*step);
            const double lag=u0-old.velocity[j];
            b += wall.gain(j)*k.lag*lag;
            c += wall.gain(j)*k.slope;
            next.velocity[j]=old.velocity[j]+k.decay*lag;
            ramp[j]=k.ramp;
        }
        const double du=(freeDQ-u0*dA-impulse*b)/(endArea+impulse*c);
        meanShearVelocity=b+c*du;
        if (!std::isfinite(meanShearVelocity))
            throw std::domain_error("non-finite Womersley wall shear");
        for (std::size_t j=0; j<wall.size(); ++j) next.velocity[j]+=ramp[j]*du;
    }
};

struct Profile {
    explicit Profile(std::size_t n, bool unsteady=true)
        : history(n), trial(n), variance(n), midpoint(n), left(n), right(n) {
        for (auto& h:history) h.unsteadyWall=unsteady;
    }
    bool unsteadyWall() const { return history.front().unsteadyWall; }
    std::vector<History> history, trial;
    std::vector<double> variance, midpoint, left, right;
};

// At fixed history the acoustic eigenvalues are U +/- sqrt(c^2 + D).
// The additional local history variables have zero homogeneous speed.
inline double speed(double c, double d) {
    return std::sqrt(c*c+d);
}

// Integral of sqrt(c(a)^2+D) da/a for c proportional to a^(1/4),
// normalized at the same reference speed as the ordinary elastic law.
inline double invariant(double c, double reference, double d) {
    if (d == 0.) return 4.*(c-reference);
    const double root = std::sqrt(d);
    const double b0 = speed(reference,d);
    const double delta = (c-reference)*(c+reference)/(speed(c,d)+b0);
    return 4.*(delta + root*(std::log(c/reference)-std::log1p(delta/(b0+root))));
}

} // namespace eon::cardio1d::womersley
