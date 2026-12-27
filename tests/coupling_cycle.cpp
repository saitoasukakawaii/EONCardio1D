#include "eoncardio1d/CycleMonitor.hpp"
#include "eoncardio1d/TimeGrid.hpp"
#include <iostream>
using namespace eon::cardio1d;
void check(bool x,const char* m){if(!x)throw std::runtime_error(m);}
void stepGrid(){
    CycleMonitor phases(0.,.8,40,{1.},.01);
    double t=0.;
    std::size_t steps=0;
    for(int sample=0;sample<80*40;++sample){
        const double target=phases.nextTime();
        while(t<target){
            const double h=stepToPhase(t,target,.0002);
            check(std::abs(h-.0002)<2.e-14,"uneven macro-step or roundoff tail");
            check(windowSubsteps(t,t+h,.00004)==5,"RK4 count changed with absolute clock");
            t+=h;
            ++steps;
        }
        phases.observe(t,{1.});
    }
    check(steps==320000 && t==64.,"phase endpoint drift");
    check(windowSubsteps(0.,1.,.125)==8,"integral subdivision");
    check(windowSubsteps(0.,1.+1.e-10,.125)==9,"overlong step accepted");
    check(windowSubsteps(17.,17.01,.003)==4,"fractional subdivision");
    t=17.;
    for(int j=0;j<4;++j){
        const auto h=stepToPhase(t,17.01,.003);
        check(std::abs(h-.0025)<5.e-15,"fractional phase step");
        t+=h;
    }
    check(t==17.01,"missed fractional endpoint");
    bool failed=false;
    try{(void)windowSubsteps(0.,1.,.1,9);}catch(const std::runtime_error&){failed=true;}
    check(failed,"substep budget bypassed");
    failed=false;
    try{(void)stepToPhase(1.,2.,1.e-22);}catch(const std::runtime_error&){failed=true;}
    check(failed,"unrepresentable step accepted");
}
int main() try {
    stepGrid();
    CycleMonitor m(0.,.8,4,Vector{1.,1e-6},.01,3,2);
    auto beat=[&](double offset,double spike){
        std::optional<CycleStatus> status;
        for(int k=0;k<4;++k)status=m.observe(m.nextTime(),Vector{100.+10*k+offset,k==1?spike:0.});
        return *status;
    };
    auto a=beat(0,0);check(!a.error&&!a.converged&&a.cycles==1,"initial beat");
    a=beat(.1,0);check(a.error&&*a.error<.01&&a.stableCycles==1&&!a.converged,"one pass");
    a=beat(.2,5e-7);check(a.error&&*a.error==.5&&a.worstChannel==1&&a.stableCycles==0,"floor-normalized spike resets streak");
    a=beat(.3,5e-7);check(a.stableCycles==1&&!a.converged,"reset recovery");
    a=beat(.4,5e-7);check(a.stableCycles==2&&a.converged,"two consecutive cycles");
    bool failed=false;try{m.observe(m.nextTime()+.01,Vector{1,2});}catch(const std::invalid_argument&){failed=true;}
    check(failed,"wrong phase accepted");
    failed=false;try{m.observe(m.nextTime(),Vector{1,std::numeric_limits<double>::quiet_NaN()});}catch(const std::runtime_error&){failed=true;}
    check(failed,"nonfinite state accepted");
    check(!m.observe(m.nextTime(),Vector{1,2}),"invalid observation advanced phase");
    std::cout<<"phase monitor: aligned waveform errors and consecutive-cycle acceptance passed\n";return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
