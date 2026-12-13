#include "eoncardio1d/VenousValve.hpp"
#include <iostream>
using namespace eon::cardio1d;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
int main()try {
    // Exact affine total-head characteristics: H(q)=H0-rho*c*q/A.
    constexpr double a=3e-5,c=2.,rho=1060.;
    constexpr double Z=rho*c/a;
    const auto face=[](double H,double q) {
        return PortSample{a,H-Z*q-0.5*rho*(q/a)*(q/a),q,c,-Z};
    };
    const ValveLaw law{2e8,1.};
    for(double delta:{-10.,0.,1.,1.001,2.,10.,100.}) {
        auto v=solveVenousValve(law,rho,[&](double q){return face(60.+delta,q);},
                                         [&](double q){return face(60.,q);});
        const double expected=std::max(0.,delta-law.crackingPressure)/(2*Z+law.resistance);
        check(std::abs(v.flow-expected)<1e-16,"analytic valve flow");
        check(v.open==(expected>0)&&v.flow>=0&&v.lossPower>=0,"valve complementarity");
        check(v.upstream.outflow+v.downstream.outflow==0,"valve mass conservation");
        if(v.open)check(std::abs(v.headDrop-law.crackingPressure-law.resistance*v.flow)<1e-8,"head law");
        else check(v.headDrop<=law.crackingPressure,"closed valve inequality");
    }
    bool reject=false;try {solveVenousValve({-1.,0.},rho,[&](double q){return face(60.,q);},[&](double q){return face(60.,q);});}
    catch(const std::invalid_argument&){reject=true;}check(reject,"negative resistance accepted");
    reject=false;try {solveVenousValve({0.,0.},rho,[&](double q){return face(1e9,q);},[&](double q){return face(0.,q);});}
    catch(const std::runtime_error&){reject=true;}check(reject,"infeasible supercritical valve root accepted");
    std::cout<<"massless venous valve complementarity tests passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
