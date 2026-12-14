#include "mynard_power_law.hpp"
#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
using litval::MynardPowerLaw;
int main() try {
    constexpr double mm=133.322387415;
    // Table II (Mynard et al. 2012): A0 cm2, c0 m/s, P0 mmHg.
    const std::array<std::array<double,3>,6> params{{{6.8,5.,90.},{6.8,5.,90.},{6.,1.5,5.},{7.1,2.5,15.},{7.1,2.5,15.},{10.,1.5,7.}}};
    double inv=0.,dp=0.,di=0.,df=0.;int cases=0;
    for(const auto& x:params){
        MynardPowerLaw law{1060.,x[0]*1e-4,x[1],x[2]*mm,-10*mm,0.};
        if(law.area(law.P0)!=law.A0||law.pressure(law.A0)!=law.P0||law.speed(law.A0)!=law.c0)throw std::runtime_error("reference state");
        for(double f:{.2,.5,.8,1.,1.2,1.8}){
            const double A=f*law.A0,h=1e-5*A,p=law.pressure(A),c=law.speed(A);
            inv=std::max(inv,std::abs(law.area(p)/A-1));
            dp=std::max(dp,std::abs((law.pressure(A+h)-law.pressure(A-h))/(2*h)/law.derivative(A)-1));
            di=std::max(di,std::abs((law.invariant(A+h)-law.invariant(A-h))/(2*h)/(c/A)-1));
            df=std::max(df,std::abs((law.potential(A+h)-law.potential(A-h))/(2*h)/(c*c)-1));++cases;
        }
        bool failed=false;try{(void)law.area(law.Pcollapse);}catch(const std::domain_error&){failed=true;}
        if(!failed)throw std::runtime_error("collapse pressure accepted");
    }
    std::cout<<std::setprecision(17)<<"cases="<<cases<<" max_inverse_rel="<<inv<<" max_dpda_rel="<<dp<<" max_invariant_deriv_rel="<<di<<" max_potential_deriv_rel="<<df<<'\n';
    if(inv>1e-10||std::max({dp,di,df})>1e-7)throw std::runtime_error("law audit failed");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
