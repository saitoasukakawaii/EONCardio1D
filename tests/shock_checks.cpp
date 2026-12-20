#include <eoncardio1d/ShockTube.hpp>
#include <iostream>
using namespace eon::cardio1d::shock;
void check(bool ok){if(!ok)throw std::runtime_error("shock regression failed");}
void closeEnough(double x,double y,double t=1.e-11){check(std::isfinite(x)&&std::abs(x-y)<t);}
int main()try{
    Law a{.000314,20005.,0.,1000.},v{.000314,333.,0.,1000.,true};
    for(Law m:{a,v}){
        U l{1.15*m.a0,.5*m.a0},r{.8*m.a0,-.1*m.a0};
        auto z=homogeneous(l,r,m),w=homogeneous({r.a,-r.q},{l.a,-l.q},m);
        closeEnough(z.l.q,w.l.q);closeEnough(z.l.a,-w.l.a);
        for(double b:{l.a,r.a}){
            closeEnough(m.sec(b,b),m.c(b)*m.c(b));
            closeEnough(m.sec(b,1.4*b),(m.phi(1.4*b)-m.phi(b))/(.4*b),1e-9);
        }
    }
    // A2: at xi=0 the solution lies in the left fan, where u=c.
    double sonic=.8*a.c(.001);
    auto flux=homogeneous({.001,0},{.0001,0},a);
    closeEnough(flux.l.a,.001*std::pow(.8,4)*sonic);
    closeEnough(flux.r.q,a.flux({.001*std::pow(.8,4),flux.l.a}).q);
    Law b{.000156765,58725,3999.66,1050},c{.00031353,587250,0.,1050};
    auto l=U{1.6*b.a0,1.6*b.a0},r=U{1.05*c.a0,0};
    auto z=connect(l,r,b,c);
    closeEnough(z.l.a,.0002701032581);closeEnough(z.r.a,.000337923492952);
    closeEnough(z.l.u(),.555312598616);closeEnough(z.r.u(),.443863020117);
    closeEnough(z.l.q,z.r.q,1e-18);closeEnough(b.head(z.l),c.head(z.r));
    auto f=face(l,r,b,c);
    check(f.l.a==f.r.a&&f.l.q!=f.r.q);
    auto jump=face(z.l,z.r,b,c);
    closeEnough(jump.l.a,z.l.q);closeEnough(jump.r.q,c.flux(z.r).q);
    bool rejected=false;
    try{connect({l.a,10*l.a},r,b,c);}catch(const std::domain_error&){rejected=true;}
    check(rejected);
    std::vector<U> y={{a.a0,-20*a.a0},{a.a0,20*a.a0}};
    auto initial=y;Tube t(2);rejected=false;
    try{t.step(y,std::vector<Law>(2,a),y[0],y[1],.01,.001,.45);}
    catch(const std::domain_error&){rejected=true;}
    check(rejected&&initial[0].q==y[0].q&&initial[1].a==y[1].a);
    std::cout<<"shock checks passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
