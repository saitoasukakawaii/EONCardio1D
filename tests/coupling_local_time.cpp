#include "eoncardio1d/LocalTime.hpp"
#include <array>
#include <iostream>
using namespace eon::cardio1d;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main()try {
    const std::array<double,4> limits{.125,.25,.5,1.};
    const auto p=planLocalTime(.5,limits,.5);
    require(p.ticks==8 && p.updates==std::vector<std::size_t>{8,4,2,1},"dyadic scheduler");
    for(std::size_t k=0;k<limits.size();++k)require(.5/p.updates[k]<=.5*limits[k] && p.stride(k)*p.updates[k]==p.ticks,"local schedule");
    BoundaryFluxRegister r;
    r.add(.125,{2,4,8,16});r.add(.375,{4,8,16,32});
    const auto f=r.finish(.5);
    require(f.leftA==3.5&&f.rightA==7&&f.leftQ==14&&f.rightQ==28,"independent mass and momentum quadrature");
    bool failed=false;try{r.finish(.5);}catch(const std::runtime_error&){failed=true;}require(failed,"register consumed exactly once");
    failed=false;try{planLocalTime(.5,limits,.5,4);}catch(const std::runtime_error&){failed=true;}require(failed,"tick budget");
    failed=false;try{planLocalTime(.5,std::array<double,1>{0.});}catch(const std::invalid_argument&){failed=true;}require(failed,"invalid CFL");
    failed=false;try{r.add(-.5,{1,2,3,4});}catch(const std::runtime_error&){failed=true;}require(failed,"invalid flux duration");
    r.add(.5,{1,2,3,4});require(r.finish(.5).rightQ==4,"register valid after rejection");
    std::cout<<"local time schedule and integrated flux checks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
