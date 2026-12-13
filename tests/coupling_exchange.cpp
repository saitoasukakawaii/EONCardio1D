#include "eoncardio1d/Exchange.hpp"
#include <iostream>
using namespace eon::cardio1d;
int main() try {
    const PortWindowExchange a{0.,0.01,1e-8,12000.,1.2e-4};
    const PortWindowExchange b{0.,0.01,-1e-8,12000.,-1.2e-4};
    auto r=compareExchange(a,b);
    if(r.pressure!=0 || r.volume!=0 || r.pressureWork!=0) throw std::runtime_error("paired sign balance");
    auto c=b;c.meanPressure-=100.;c.outwardPressureWork+=1e-6;
    r=compareExchange(a,c);
    if(r.pressure!=100 || std::abs(r.pressureWork-1e-6)>1e-18) throw std::runtime_error("work balance");
    bool rejected=false;try {c.endTime=0.02;compareExchange(a,c);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected) throw std::runtime_error("time mismatch accepted");
    std::cout<<"exchange checks passed\n";return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
