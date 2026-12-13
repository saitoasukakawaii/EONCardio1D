#include "eoncardio1d/AdaptiveStep.hpp"
#include <iostream>
using namespace eon::cardio1d;
void check(bool x) {if(!x) throw std::runtime_error("adaptive check failed");}
int main() try {
    double time=2.; int attempts=0, commits=0;
    auto r=retryStep(time,0.125,[&](double h) {
        ++attempts;
        if(h>0.032) throw std::runtime_error("synthetic CFL reject");
        ++commits; time+=h; return h;
    });
    check(r.acceptedDt==0.03125 && r.result==r.acceptedDt && r.rejectedAttempts==2);
    check(attempts==3 && commits==1 && time==2.03125);
    attempts=0; bool failed=false;
    try { retryStep(time,0.125,[&](double)->double{++attempts;throw std::invalid_argument("configuration");}); }
    catch(const std::invalid_argument&) {failed=true;}
    check(failed && attempts==1 && commits==1);
    attempts=0; failed=false;
    try { retryStep(time,0.125,[&](double)->double{++attempts;throw std::runtime_error("reject");},RetryPolicy{0.04,0.5,10}); }
    catch(const std::runtime_error&) {failed=true;}
    check(failed && attempts==2 && commits==1);
    attempts=0; failed=false;
    try { retryStep(1e20,0.125,[&](double){++attempts;return 1.;}); }
    catch(const std::invalid_argument&) {failed=true;}
    check(failed && attempts==0);
    std::cout<<"adaptive checks passed\n";return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
