#include "eoncardio1d/StenosisGeometry.hpp"
#include <array>
#include <iostream>
#include <limits>
using namespace eon::cardio1d;
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class F> void rejects(F f){bool failed=false;try{f();}catch(const std::invalid_argument&){failed=true;}require(failed,"invalid stenosis input accepted");}
int main() try {
    constexpr double pi=3.14159265358979323846, rho=1060., mu=.004, length=.006, radius=.003;
    const double a0=stenosisReferenceArea(radius);
    require(a0==pi*radius*radius,"reference area");
    double previous=0.;
    for(double rate:{0.,.5,.8,.95}){
        const double a=stenosisAreaFromReduction(a0,rate);
        auto k=stenosisCoefficients(a0,a,length,rho,mu);
        // Existing formulas, independently evaluated with a different grouping.
        const double ds=2*std::sqrt(a/pi);
        const double l=8*pi*mu*(.83*length+1.64*ds)/(a*a);
        const double q=.76*rho*std::pow(1/a-1/a0,2);
        const double m=1.2*rho*length/a0;
        require(std::abs(k.linear/l-1)<2e-14&&std::abs(k.inertial/m-1)<2e-14,"linear/inertial coefficient");
        require(rate==0?k.quadratic==0:std::abs(k.quadratic/q-1)<2e-14,"quadratic coefficient");
        require(k.quadratic>=previous,"quadratic loss monotonicity");previous=k.quadratic;
    }
    const auto inviscid=stenosisCoefficients(a0,a0/2,0.,rho,0.);
    require(inviscid.linear==0.&&inviscid.inertial==0.&&inviscid.quadratic>0.,"inviscid zero-length limit");
    const auto nan=std::numeric_limits<double>::quiet_NaN(), inf=std::numeric_limits<double>::infinity();
    for(double x:{0.,-1.,nan,inf,1e-300,1e300})rejects([&]{stenosisReferenceArea(x);});
    for(double x:{-1.,1.,2.,nan,inf})rejects([&]{stenosisAreaFromReduction(a0,x);});
    for(double x:{0.,-1.,a0*2,nan,inf,1e-300})rejects([&]{stenosisCoefficients(a0,x,length,rho,mu);});
    for(double x:{-1.,nan,inf}){
        rejects([&]{stenosisCoefficients(a0,a0/2,x,rho,mu);});
        rejects([&]{stenosisCoefficients(a0,a0/2,length,rho,x);});
    }
    for(double x:{0.,-1.,nan,inf})rejects([&]{stenosisCoefficients(a0,a0/2,length,x,mu);});
    std::cout<<"stenosis geometry: four severity cases, inviscid limit, 27 invalid inputs passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
