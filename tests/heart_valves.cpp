#include "heartModel.h"
#include <array>
#include <cmath>
#include <iostream>

// At equal mitral and aortic flows the ventricular pressure is unchanged
// when both flows reverse. Subtracting the two derivatives cancels the
// pressure terms and isolates the quadratic valve resistance.
int main() {
    const auto config = YAML::Load("blood: {rho: 1060.0}\nheart0D: {heart0DModelType: LIANG2014}");
    Heart heart(config, 1.);
    heart.P0 = 73327.1;
    heart.yRK4[0] = .01;
    heart.yRK4[3] = .02;
    const std::array<double, 2> areaLength = {
        heart.yRK4[0]*Aeff_av_max*l_av, heart.yRK4[3]*Aeff_va_max*l_va
    };
    const auto rates = [&](double flow) {
        heart.yRK4[1] = heart.yRK4[4] = flow;
        heart.dydt_heart(.1);
        return std::array<double, 2>{heart.dydt[1], heart.dydt[4]};
    };
    for (double q : {.75, 1.4750969642}) {
        const auto positive = rates(q);
        const auto negative = rates(-q);
        for (int i = 0; i < 2; ++i) {
            const double expected = -q*q/areaLength[i];
            const double actual = positive[i]-negative[i];
            if (!(std::abs(actual-expected) < 1.e-9)) {
                std::cerr << (i ? "aortic" : "mitral") << " valve flow " << q
                          << " expected " << expected << " got " << actual << '\n';
                return 1;
            }
        }
    }
    std::cout << "Fractional valve flow checks passed\n";
}
