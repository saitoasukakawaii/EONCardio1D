#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <array>
#include <iomanip>
#include <iostream>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void near(double a,double b,double scale,double& worst){
    const double err=std::abs(a-b)/std::max({scale,std::abs(a),std::abs(b)});
    if(!std::isfinite(err)||err>2e-9){std::cerr<<"actual="<<a<<" expected="<<b<<" error="<<err<<'\n';throw std::runtime_error("native junction correction mismatch");}
    worst=std::max(worst,err);
}
YAML::Node config(int topology,bool legacy,bool venous,bool resistance){
    auto cfg=YAML::Load("blood: {rho: 1060., mu: 0.004, sigma: 0.5}\nsolver: {Period: 1., Ccfl: .4, couplingConservativeJunctions: true}\nnetwork: []");
    const auto append=[&](int start,int end,bool inlet,bool outlet){
        auto v=YAML::Load("{L: 0.04, M: 5, R0: 0.003, E: 700000., h0: 0.0003, Pd: 0., Pext: 0.}");
        v["label"]="v"+std::to_string(cfg["network"].size());v["sn"]=start;v["tn"]=end;
        v["reconstruction"]=legacy?"legacy":"mc";
        if(venous){v["vesselType"]="vein";v.remove("E");v["K"]=40.;}
        if(inlet)v["inlet"]="external";else if(resistance)v["R_proximal"]=1e7;
        if(outlet)v["outletType"]="external";else if(resistance)v["R_distal"]=1e7;
        cfg["network"].push_back(v);
    };
    if(topology==5){append(1,3,true,false);append(2,3,true,false);append(3,4,false,true);}
    else{append(1,2,true,false);for(int j=0;j<topology-1;++j)append(2,3+j,false,true);}
    return cfg;
}
void run(int topology,bool legacy,bool venous,bool resistance,double& worst,std::size_t& probes,bool csl=false){
    auto cfg=config(topology,legacy,venous,resistance);
    if(csl)for(auto v:cfg["network"])v["reconstruction"]="characteristic_csl";
    CoupledNetwork n(cfg);auto e=n.makeCellResidualEvaluator();
    const auto checkpoint=n.checkpointCommitted();const auto& l=e->layout();auto x=n.committedCellState();
    const auto profile=csl?std::array{.01,.034,.04,.047,.076}:std::array{.01,.021,.039,.052,.076};
    for(const auto& b:l.blocks())for(std::size_t j=0;j<b.cells;++j){
        x[b.areaOffset+j]*=1.+profile[j];x[b.flowOffset+j]=1e-8*(1.+12.*profile[j]);
    }
    std::vector<PortCommand> cmd;std::vector<CellPortCommandDirection> dc(n.ports().size());
    for(const auto& p:n.ports())cmd.push_back({p.node,Control::pressure,venous?5.:200.});
    std::reverse(cmd.begin(),cmd.end());
    constexpr double dt=1e-4;
    const auto entries=e->junctionCrossEntries(x,cmd,dt);
    require(!entries.empty()&&e->directionalBaseStats().builds==1,"missing cross-vessel correction or base reuse");
    const auto owner=[&](std::size_t k){
        for(std::size_t j=0;j<l.blocks().size();++j){const auto& b=l.blocks()[j];if(k>=b.areaOffset&&k<b.flowOffset+b.cells)return j;}
        throw std::logic_error("bad column owner");
    };
    for(const auto& a:entries)require(owner(a.row)!=owner(a.column),"same-vessel term in correction");
    const SparseCouplingBlock cross(l.size(),l.size(),entries);
    // One vessel at a time, arbitrary directions in every cell including
    // the interior and legacy penultimate endpoint. Compare all off-vessel
    // rows with the complete native analytic BE JVP, not the local helper.
    for(const auto& b:l.blocks())for(int k=0;k<3;++k){
        Vector d(l.size());
        for(std::size_t j=0;j<b.cells;++j){d[b.areaOffset+j]=1e-7*std::sin(.6*j+k+.2);d[b.flowOffset+j]=1e-8*std::cos(.7*j+k+.1);}
        const auto full=e->evaluateDirection(x,cmd,d,dc);
        require(full.smooth,"junction fixture must be smooth");
        const auto actual=cross.apply(d);
        for(std::size_t j=0;j<d.size();++j)if(j<b.areaOffset||j>=b.flowOffset+b.cells)
            near(actual[j],-dt*full.rhsDirection[j],1e-10,worst);
        ++probes;
    }
    auto t=e->vesselBlockTridiagonal(x,dt);
    FrozenJunctionCorrection pc(l.size(),[t](const Vector& r){return t.apply(r);},entries);
    require(pc.correctionRows()>0,"empty endpoint factor");
    for(int k=0;k<3;++k){
        Vector r(l.size());for(std::size_t j=0;j<r.size();++j)r[j]=1e-7*std::sin(.23*j+k+.3);
        const auto y=pc.apply(r),ey=cross.apply(y);auto reduced=r;
        for(std::size_t j=0;j<r.size();++j)reduced[j]-=ey[j];
        const auto ref=t.apply(reduced);
        for(std::size_t j=0;j<r.size();++j)near(y[j],ref[j],1e-10,worst);
        require(y==pc.apply(r),"frozen endpoint inverse changed");
    }
    require(n.checkpointCommitted()==checkpoint&&!n.hasTrial(),"correction changed accepted state");
    std::cout<<"native junction topology="<<topology<<" legacy="<<legacy<<" csl="<<csl<<" venous="<<venous
        <<" resistance="<<resistance<<" rows="<<pc.correctionRows()<<" entries="<<entries.size()<<" PASS\n";
}
}
int main()try{
    std::size_t cases=0,probes=0;double worst=0.;
    for(bool legacy:{false,true}){
        for(int degree:{2,3,4,5}){run(degree,legacy,false,false,worst,probes);++cases;}
        run(2,legacy,true,false,worst,probes);++cases;
        run(2,legacy,false,true,worst,probes);++cases;
    }
    for(int degree:{2,3,4,5}){run(degree,false,false,false,worst,probes,true);++cases;}
    run(2,false,false,true,worst,probes,true);++cases;
    run(2,false,true,false,worst,probes,true);++cases;
    require(cases==18&&probes==144,"native fixture coverage");
    std::cout<<std::setprecision(12)<<"native junction correction configurations="<<cases<<" probes="<<probes
        <<" max_scaled_error="<<worst<<" PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
