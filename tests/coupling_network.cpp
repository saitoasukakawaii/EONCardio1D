#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/LoadedNetwork.hpp"
#include <numbers>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
using namespace eon::cardio1d;
void check(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }
YAML::Node config(bool vein=false) {
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    if (vein) {
        auto v=c["network"][0]; v["vesselType"]="vein"; v["Pd"]=0;
        v["Pext"]=66.661; v["Pinit"]=60.;
    }
    return c;
}
void transactions(bool vein) {
    CoupledNetwork net(config(vein));
    check(net.ports().size()==2 && net.ports()[0].end==End::inlet && net.ports()[1].end==End::outlet,"port topology");
    const auto V=net.volume(), dt=0.4*net.maxDt();
    const double p=vein?60.:10000.;
    const std::array rest{PortCommand{1,Control::pressure,p},PortCommand{2,Control::pressure,p}};
    auto r=net.trialStep(dt,rest);
    check(std::abs(r.ports[0].fluxState.outflow)<1e-14,"rest inlet");
    check(std::abs(r.ports[1].fluxState.outflow)<1e-14,"rest outlet");
    check(std::abs(r.volumeAfter-V)<1e-12*V,"rest volume");
    const double q=vein?1e-8:1e-7;
    const std::array commands{PortCommand{2,Control::outflow,0},PortCommand{1,Control::outflow,-q}};
    net.rollback();
    const auto original=net.committedFields();
    auto a=net.trialStep(dt,commands);
    bool snapshotRejected=false;
    try { (void)net.committedFields(); } catch(const std::logic_error&) {snapshotRejected=true;}
    check(snapshotRejected,"uncommitted field snapshot exposed");
    check(net.time()==0 && net.volume()==V && net.hasTrial(),"trial mutated committed state");
    check(a.ports[0].fluxState.outflow==-q && a.ports[1].fluxState.outflow==0,"port orientation/order");
    check(std::abs(a.volumeAfter-V-dt*q)<1e-12*V,"finite-volume conservation");
    check(std::abs(a.volumeResidual)<1e-12*V,"volume residual");
    auto b=net.trialStep(dt,commands);
    check(a.volumeAfter==b.volumeAfter && a.ports[0].fluxState.pressure==b.ports[0].fluxState.pressure,"repeatability");
    bool failed=false;
    try { const std::array bad{PortCommand{1,Control::outflow,1.},PortCommand{2,Control::outflow,0}}; net.trialStep(dt,bad); }
    catch (const std::exception&) { failed=true; }
    check(failed && !net.hasTrial() && net.time()==0 && net.volume()==V,"failure rollback");
    const auto recovered=net.committedFields();
    check(original.size()==recovered.size() && original[0].area==recovered[0].area &&
          original[0].flow==recovered[0].flow,"committed field snapshot did not roll back");
    const auto good=net.trialStep(dt,commands); net.commit();
    check(net.committedFields()[0].area!=original[0].area,"commit did not update field snapshot");
    check(net.time()==dt && net.volume()==good.volumeAfter && !net.hasTrial(),"commit");
    net.trialStep(0.4*net.maxDt(),rest); net.rollback(); net.rollback();
    check(net.time()==dt && net.volume()==good.volumeAfter,"explicit rollback");
}
void implicitRCR() {
    CoupledNetwork net(config());
    constexpr double Rp=1e8, Rd=1e9, C=1e-10, Pv=8000.;
    double Pc=10000., q=0.;
    for (int step=0;step<20;++step) {
        const double dt=0.35*net.maxDt();
        bool accepted=false;
        for (int iter=0;iter<15;++iter) {
            const std::array commands{PortCommand{1,Control::outflow,-1e-7},PortCommand{2,Control::outflow,q}};
            auto r=net.trialStep(dt,commands);
            const auto& out=r.ports[1].fluxState;
            const double denom=1+dt/(C*Rd);
            const double nextPc=(Pc+dt*(q+Pv/Rd)/C)/denom;
            const double residual=out.pressure-(nextPc+Rp*q);
            if (std::abs(residual)<1e-6) {
                check(std::abs(C*(nextPc-Pc)-dt*(q-(nextPc-Pv)/Rd))<1e-16,"RCR mass");
                check(std::abs(r.volumeResidual)<1e-12*r.volumeBefore,"coupled mass");
                Pc=nextPc; net.commit(); accepted=true; break;
            }
            q-=residual/(out.dPressureDOutflow-Rp-dt/(C*denom));
        }
        check(accepted,"RCR Newton did not converge");
    }
}
void macroTransactions(bool vein,bool visco,bool parallel) {
    auto cfg=config(vein);
    cfg["solver"]["couplingParallel"]=parallel;
    if(visco) {
        cfg["solver"]["couplingElasticViscoPorts"]=true;
        cfg["network"][0]["viscoelastic"]=true;
    }
    CoupledNetwork net(cfg);
    const double dt=2.1*net.maxDt(), V=net.volume(), q=vein?1e-8:1e-7;
    const std::array commands{PortCommand{1,Control::outflow,-q},PortCommand{2,Control::outflow,0}};
    auto a=net.trialWindow(dt,commands,0.4);
    check(a.substeps>1 && net.time()==0 && net.volume()==V,"macro transaction");
    check(std::abs(a.ports[0].outwardVolume+dt*q)<1e-12*V,"per-port integrated flux");
    check(std::abs(a.volumeResidual)<1e-11*V,"macro volume balance");
    auto b=net.trialWindow(dt,commands,0.4);
    check(a.volumeAfter==b.volumeAfter && a.ports[0].meanPressure==b.ports[0].meanPressure,"macro repeatability");
    bool failed=false;
    try { net.trialWindow(dt,commands,0.4,1); } catch(const std::runtime_error&) {failed=true;}
    check(failed && !net.hasTrial() && net.time()==0 && net.volume()==V,"partial macro rollback");
    auto J=net.flowResponse(dt,Vector{-q,0},Vector{q,q},0.4);
    check(J.size()==2 && J[0].size()==2 && J[0][0]<0 && J[1][1]<0 && !net.hasTrial(),"native response");
    auto c=net.trialWindow(dt,commands,0.4);
    check(c.volumeAfter==a.volumeAfter && c.ports[0].meanPressure==a.ports[0].meanPressure,"rollback including history");
    net.commit(); check(net.time()==dt && net.volume()==c.volumeAfter,"macro commit");
    auto clone=net.cloneCommitted();
    CoupledNetwork resumed(cfg);resumed.restoreCommitted(net.checkpointCommitted());
    check(resumed.checkpointCommitted()==net.checkpointCommitted(),"visco checkpoint round trip");
    // Stateful-node groundwork must not change the existing v1 format.
    const auto v1=net.checkpointCommitted();
    check(v1.rfind("EON1D 1 ",0)==0,"stateless network checkpoint format changed");
    auto spoof=v1;spoof[6]='2';
    for(const auto& bad:{spoof,v1+"STENOSIS 1 1 0 "}) {
        bool rejected=false;
        try{resumed.restoreCommitted(bad);}catch(const std::invalid_argument&){rejected=true;}
        check(rejected&&resumed.checkpointCommitted()==v1,"unexpected history changed a v1 checkpoint");
    }
    const auto h=0.2*net.maxDt();
    const auto cr=clone->trialStep(h,commands),nr=net.trialStep(h,commands);
    check(cr.volumeAfter==nr.volumeAfter&&cr.ports[0].meanPressure==nr.ports[0].meanPressure,"clone with history replay");
    auto restored=resumed.trialStep(h,commands);
    check(restored.volumeAfter==nr.volumeAfter&&restored.ports[0].meanPressure==nr.ports[0].meanPressure,"visco checkpoint replay");
    clone->commit();net.commit();resumed.commit();
    check(resumed.checkpointCommitted()==net.checkpointCommitted(),"visco checkpoint continued history");
    const auto cf=clone->committedFields(),nf=net.committedFields();
    check(cf[0].area==nf[0].area&&cf[0].flow==nf[0].flow&&cf[0].previousArea==nf[0].previousArea,"clone with history state");
}
void parallelComparison() {
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: tube1, sn: 1, tn: 2, L: 0.05, M: 10, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: tube2, sn: 2, tn: 3, L: 0.05, M: 10, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    CoupledNetwork serial(c);
    c["solver"]["couplingParallel"]=true;
    CoupledNetwork parallel(c);
    const std::array cmd{PortCommand{1,Control::outflow,-1e-7},PortCommand{3,Control::outflow,0}};
    for(int j=0;j<3;++j) {
        double dt=1.2*std::min(serial.maxDt(),parallel.maxDt());
        auto a=serial.trialWindow(dt,cmd,0.4),b=parallel.trialWindow(dt,cmd,0.4);
        check(a.substeps==b.substeps && a.volumeAfter==b.volumeAfter,"parallel volume equivalence");
        for(std::size_t k=0;k<a.ports.size();++k)
            check(a.ports[k].meanPressure==b.ports[k].meanPressure,"parallel pressure equivalence");
        serial.commit();parallel.commit();
    }
}
void arterialInitialAndTerminal() {
    auto cfg=config();cfg["network"][0]["Pinit"]=0.;
    CoupledNetwork net(cfg);
    const double A0=std::numbers::pi*std::pow(.003,2),beta=700000.*.0003/(.75*.003);
    const double area=A0*std::pow(1.-10000./beta,2);
    check(std::abs(net.volume()-.1*area)<1e-19,"explicit arterial initial pressure");
    const std::array rest{PortCommand{1,Control::pressure,0.},PortCommand{2,Control::pressure,0.}};
    const double h=.2*net.maxDt();auto step=net.trialStep(h,rest);
    check(std::abs(step.ports[0].fluxState.outflow)+std::abs(step.ports[1].fluxState.outflow)<1e-16,"zero pressure rest");net.rollback();
    // Native single-step local analytic tangent checked against independent
    // pressure differences, then exact terminal coupling uses that tangent.
    const double q=1e-7,eps=1e-9;
    auto probe=[&](double x){const std::array c{PortCommand{1,Control::outflow,-q},PortCommand{2,Control::outflow,x}};return net.trialStep(h,c).ports[1].fluxState;};
    const auto center=probe(q);const double fd=(probe(q+eps).pressure-probe(q-eps).pressure)/(2*eps);
    net.rollback();check(std::abs(fd/center.dPressureDOutflow-1)<1e-6,"native terminal analytic derivative");
    std::vector<Outlet> loads{{{2e8,1e9,1e-10,0.},0.,0.}};
    const auto r=advanceLoadedNetwork(net,loads,h,q);
    check(net.time()==h&&std::abs(r.step.ports[1].meanPressure-r.loads[0].pressure)<1e-5,"exact native terminal step");
    const auto saved=net.checkpointCommitted();const auto pc=loads[0].pc;
    bool fail=false;try{advanceLoadedNetwork(net,loads,.1*net.maxDt(),1.);}catch(const std::runtime_error&){fail=true;}
    check(fail&&!net.hasTrial()&&net.checkpointCommitted()==saved&&loads[0].pc==pc,"failed terminal step changed accepted state");
    cfg["network"][0]["Pinit"]=-1e9;fail=false;
    try{CoupledNetwork bad(cfg);}catch(const std::invalid_argument&){fail=true;}
    check(fail,"nonpositive arterial tube-law branch accepted");
}
void fixedFieldReconstruction(bool balanced,const char* reconstruction,bool vein=false,
                              bool kv=false,bool gradient=false) {
    auto cfg=config(vein);
    auto v=cfg["network"][0];
    constexpr std::size_t cells=10;
    v["M"]=cells;
    if(balanced) {
        v.remove("R0");v["Rp"]=.003;v["Rd"]=.0028;
        v["wellBalancedArtery"]=true;
    }
    if(reconstruction)v["reconstruction"]=reconstruction;
    if(kv){
        if(gradient) v["viscoelastic_boundary"]="interior_gradient";
        else cfg["solver"]["couplingElasticViscoPorts"]=true;
        v["viscoelastic_model"]="kelvin_voigt";
        v["phi_visco"]=3000.;
    }
    CoupledNetwork net(cfg);
    check(net.supportsFixedFields(),"fixed-field reconstruction unexpectedly disabled");
    const double h=.4*net.maxDt(),base=vein?60.:10000.,load=vein?.1:300.;
    const auto initial=net.committedCellState();
    const auto rest=net.fixedFieldStep(h,initial,{base,base},Vector(2*cells),Vector(2),.8);
    for(std::size_t j=0;j<cells;++j)
        check(std::abs(rest.state[j]-initial[j])<1e-16&&std::abs(rest.state[cells+j])<1e-14,
              "fixed fields disturbed stationary pressure balance");

    // Perturb the entire driving history. Both sides of the difference
    // use native FV steps, independently of fixedFieldStep's shadow.
    const auto commands=[&](double perturbation){
        return std::array{PortCommand{1,Control::pressure,base+load*(1.+perturbation)},
                          PortCommand{2,Control::pressure,base-load*(.2+.3*perturbation)}};
    };
    constexpr double eps=1e-4;
    CoupledNetwork plus(cfg),minus(cfg);
    for(int k=0;k<6;++k){
        net.trialStep(h,commands(0.));net.commit();
        plus.trialStep(h,commands(eps));plus.commit();
        minus.trialStep(h,commands(-eps));minus.commit();
    }
    const auto before=net.checkpointCommitted();
    auto difference=[&]{
        auto dx=plus.committedCellState();const auto lo=minus.committedCellState();
        for(std::size_t i=0;i<dx.size();++i)dx[i]=(dx[i]-lo[i])/(2.*eps);
        return dx;
    };
    const auto cmd=commands(0.);
    const Vector pressure{cmd[0].value,cmd[1].value};
    const auto map=net.fixedFieldStep(h,net.committedCellState(),pressure,difference(),{load,-.3*load},.8);
    const auto upper=plus.trialStep(h,commands(eps)),lower=minus.trialStep(h,commands(-eps));
    plus.commit();minus.commit();
    const auto fd=difference();
    const auto trial=net.trialStep(h,cmd);
    const auto fields=net.trialFields().front();
    for(std::size_t j=0;j<cells;++j){
        check(std::abs(map.state[j]-fields.area[j])<1e-16&&
              std::abs(map.state[cells+j]-fields.flow[j])<1e-15,"fixed-field/native state mismatch");
    }
    for(std::size_t j=0;j<fd.size();++j)
        check(std::abs(map.stateDirection[j]-fd[j])<1e-14+1e-5*std::abs(fd[j]),
              "fixed-field state direction differs from native finite differences");
    for(std::size_t j=0;j<2;++j){
        const auto dv=(upper.ports[j].outwardVolume-lower.ports[j].outwardVolume)/(2.*eps);
        check(std::abs(map.outwardVolume[j]-trial.ports[j].outwardVolume)<1e-18&&
              std::abs(map.outwardVolumeDirection[j]-dv)<1e-18+1e-5*std::abs(dv),
              "fixed-field boundary volume or direction mismatch");
    }
    net.rollback();
    // Hold the predecessor fixed and propagate the first pressure
    // perturbation through the second substep's reconstructed slopes.
    const auto window=net.trialWindowLinearized(3.*h,cmd,.8);
    check(window.substeps==2&&window.outwardVolumeJacobian.size()==2,"missing two-step pressure tangent");
    const auto hi=net.trialWindow(3.*h,commands(eps),.8),lo=net.trialWindow(3.*h,commands(-eps),.8);
    for(std::size_t j=0;j<2;++j){
        const auto& row=window.outwardVolumeJacobian[j];
        const double dv=(hi.ports[j].outwardVolume-lo.ports[j].outwardVolume)/(2.*eps);
        check(std::abs(load*(row[0]-.3*row[1])-dv)<1e-18+1e-5*std::abs(dv),
              "window pressure derivative differs from native finite differences");
    }
    net.rollback();
    auto invalid=map.state;invalid[0]*=1.01;
    bool rejected=false;
    try{net.acceptFixedFieldStep(h,invalid,pressure,.8);}catch(const std::runtime_error&){rejected=true;}
    check(rejected&&!net.hasTrial()&&net.checkpointCommitted()==before,"fixed-field failure did not roll back");
    net.acceptFixedFieldStep(h,map.state,pressure,.8);
    check(!net.hasTrial()&&net.committedCellState()==map.state,"fixed-field acceptance lost solved state");
}
int main() try { arterialInitialAndTerminal(); transactions(false); transactions(true); implicitRCR();
    macroTransactions(false,false,false); macroTransactions(true,false,false);
    macroTransactions(false,true,false); macroTransactions(false,false,true); parallelComparison();
    // The optional factored HLL algebra build has no fixed-field API.
    if(CoupledNetwork(config()).supportsFixedFields()){
        fixedFieldReconstruction(true,nullptr);
        for(bool balanced:{false,true}) {
            fixedFieldReconstruction(balanced,"mc");
            fixedFieldReconstruction(balanced,"characteristic_csl");
        }
        fixedFieldReconstruction(true,"mc",false,true);
        fixedFieldReconstruction(true,"mc",false,true,true);
        fixedFieldReconstruction(false,nullptr,true); // venous default is MC
        fixedFieldReconstruction(false,"characteristic_csl",true);
    }
    std::cout<<"coupled network checks passed\n"; return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
