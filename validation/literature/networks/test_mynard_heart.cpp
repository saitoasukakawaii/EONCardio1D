#include "mynard_heart.hpp"
#include <iostream>
#include <stdexcept>

using namespace mynard396;
namespace {
void check(bool condition,const char* message) {
    if(!condition)throw std::runtime_error(message);
}
void close(double value,double expected) {
    check(std::isfinite(value) && std::abs(value-expected)<2e-13,"heart equation mismatch");
}
}

int main() try {
    check(Heart{}.mode==AtrialMode::erratum,"2016 correction must be the default");
    check(atrialMode("text")==atrialMode("erratum"),"legacy text alias");
    bool caught=false;
    try { atrialMode("unreviewed"); } catch(const std::invalid_argument&) { caught=true; }
    check(caught,"invalid coefficient order");
    // Right and left inflows differ, as do the outflows. Read the atrial
    // effect off the change in E, independently of the free-wall activation.
    const Vec volume{67,71,136,172};
    std::vector<Edge> edges(6);
    Heart h;
    h.valve={0,1,2,3};
    h.exit={0,1,4,5};
    for(const char* mode : {"erratum","table","text","net"}){
        h.mode=atrialMode(mode);
        for(int i=0;i<800;++i){
            const double t=i*.001;
            for(auto& e:edges)e.q=0.;
            h.update(t,volume,edges);
            const Four rest=h.E;
            close(h.pc,.5*std::exp((67.+71.+136.+172.+222.-641.)/40.));
            edges[0].q=37.;
            edges[1].q=130.;
            edges[2].q=201.;
            edges[3].q=104.;
            edges[4].q=113.;
            edges[5].q=312.;
            h.update(t,volume,edges);
            const bool printed=std::string_view(mode)=="table";
            const bool net=std::string_view(mode)=="net";
            close(rest[0]-h.E[0],(printed?.033:.050)*(net?275.:312.)/1333.22368);
            close(rest[1]-h.E[1],(printed?.050:.033)*(net?-17.:113.)/1333.22368);
            close(h.E[2],rest[2]);close(h.E[3],rest[3]);
        }
    }
    h.mode=AtrialMode::erratum;
    const Vec p{5.,9.,13.,4.,90.,5.};
    edges[0].a=0;edges[0].b=3;
    edges[1].a=1;edges[1].b=2;
    edges[2].a=2;edges[2].b=4;
    edges[3].a=3;edges[3].b=5;
    h.z={0.,.7,.3,.8};
    h.advanceGates(.001,p,edges);
    close(h.z[0],1.-std::exp(-.03*1333.22368*.001));
    close(h.z[1],.7*std::exp(-.04*4.*1333.22368*.001));
    close(h.z[2],.3*std::exp(-.02*77.*1333.22368*.001));
    close(h.z[3],.8*std::exp(-.02*1333.22368*.001));
    for(int j=0;j<4;++j)check(edges[j].g>0. && std::isfinite(edges[j].source),"valve");
    std::cout<<"Passed atrial coefficients and same-side flow at 3200 phases, "
                "pericardium, mode selection and four gates.\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
