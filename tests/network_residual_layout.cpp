#include "eoncardio1d/NetworkResidual.hpp"
#include <array>
#include <iostream>
using namespace eon::cardio1d;
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
template<class E,class F>void rejects(F f){bool bad=false;try{f();}catch(const E&){bad=true;}require(bad,"invalid input accepted");}
int main()try{
    CellResidualLayout l({{"a",3,.125,99,88},{"b",2,.25}});
    require(l.size()==10&&l.blocks()[0].areaOffset==0&&l.blocks()[0].flowOffset==3&&
            l.blocks()[1].areaOffset==6&&l.blocks()[1].flowOffset==8,"deterministic layout");
    const std::vector<double> x{1.,2.,3.,-.5,0.,.5,4.,5.,-.25,.25};
    const std::vector<double> rhs{2.,-1.,1.,.5,-.5,1.,-1.,2.,-2.,1.};
    auto old=x;constexpr double dt=.125;
    for(std::size_t j=0;j<x.size();++j)old[j]-=dt*rhs[j];
    auto residual=backwardEulerCellResidual(l,x,old,rhs,dt);
    for(double v:residual)require(v==0.,"manufactured BE equation");
    const std::array<double,2> port{-1.,.5};
    auto balance=spatialMassBalance(l,rhs,port);
    require(balance.inventoryRate==.5&&balance.outwardFlow==-.5&&balance.defect==0.,"weighted volume ledger");
    auto changed=rhs;changed[0]+=1.;balance=spatialMassBalance(l,changed,port);
    require(balance.defect==.125,"detect mass defect");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    rejects<std::invalid_argument>([]{CellResidualLayout bad({});});
    rejects<std::invalid_argument>([]{CellResidualLayout bad({{"",1,1.}});});
    rejects<std::invalid_argument>([]{CellResidualLayout bad({{"a",1,1.},{"a",1,1.}});});
    rejects<std::invalid_argument>([]{CellResidualLayout bad({{"a",0,1.}});});
    rejects<std::invalid_argument>([]{CellResidualLayout bad({{"a",1,0.}});});
    rejects<std::invalid_argument>([&]{CellResidualLayout bad({{"a",1,nan}});});
    rejects<std::invalid_argument>([]{CellResidualLayout bad({{"a",std::numeric_limits<std::size_t>::max(),1.}});});
    rejects<std::invalid_argument>([&]{l.validateState(std::span<const double>(x).first(9));});
    auto bad=x;bad[6]=0.;rejects<std::invalid_argument>([&]{l.validateState(bad);});
    bad=x;bad[3]=nan;rejects<std::invalid_argument>([&]{l.validateState(bad);});
    rejects<std::invalid_argument>([&]{backwardEulerCellResidual(l,x,old,rhs,0.);});
    rejects<std::invalid_argument>([&]{backwardEulerCellResidual(l,x,old,rhs,nan);});
    rejects<std::invalid_argument>([&]{spatialMassBalance(l,rhs,std::array{nan});});
    auto huge=rhs;huge[3]=std::numeric_limits<double>::max();
    rejects<std::runtime_error>([&]{backwardEulerCellResidual(l,x,old,huge,2.);});
    std::cout<<"cell residual layout: deterministic offsets, signed flows, BE equation, volume ledger; 14 invalid inputs rejected\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
