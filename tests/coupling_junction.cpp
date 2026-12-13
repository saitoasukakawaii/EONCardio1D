#include "eoncardio1d/JunctionAudit.hpp"
#include <array>
#include <iostream>
using namespace eon::cardio1d;
void check(bool x) {if(!x) throw std::runtime_error("junction check failed");}
int main() try {
    const std::array<JunctionFace,3> split{{{3e-5,3e-6,3.,0.1,0.1,10.},
        {2e-5,-1e-6,2.,-0.05,-0.05,10.},{2e-5,-2e-6,2.,-0.1,-0.1,10.}}};
    auto r=auditJunction(split);check(std::abs(r.mass)<1e-20 && r.characteristic==0. && r.head==0.);
    for(int kind=0;kind<5;++kind) {
        auto bad=split;
        if(kind==0) bad[1].outflow=0.;
        if(kind==1) bad[1].head+=0.1;
        if(kind==2) bad[1].characteristic+=0.01;
        if(kind==3) bad[1].area=0.;
        if(kind==4) bad[1].outflow=-1e-3;
        bool failed=false;try{auditJunction(bad);}catch(const std::runtime_error&){failed=true;}
        check(failed);
    }
    auto merge=split;for(auto& f:merge) {f.outflow=-f.outflow;f.characteristic=-f.characteristic;f.interiorCharacteristic=-f.interiorCharacteristic;}
    check(std::abs(auditJunction(merge).mass)<1e-20);
    std::cout<<"junction audit checks passed\n";return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
