#include "eoncardio1d/CoupledNetwork.hpp"
#include "VesselPlan.h"
#include "eoncardio1d/ShockNetwork.hpp"
#include "eoncardio1d/CuffDriver.hpp"
#include "eoncardio1d/JunctionDriver.hpp"
#include "ArterialWindowTangent.hpp"
#include "eoncardio1d/JunctionAudit.hpp"
#include "eoncardio1d/JunctionHistory.hpp"
#include "eoncardio1d/JunctionTangent.hpp"
#include "eoncardio1d/ReconstructionTangent.hpp"
#include "eoncardio1d/TerminalPortTangent.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <climits>
#include <exception>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <iomanip>
#include <locale>
#include <sstream>
#include <utility>

namespace eon::cardio1d {
namespace {
// All these arrays are owned by NetworkStorage. Preserve the allocation and
// restore contents, never invalidate any of the Artery spans.
auto mutableFields(Artery& v) {
    return std::array{v.Aold,v.Qold,v.U,v.c,v.P,v.WSS,v.deltaA,v.deltaQ,
                      v.cellAl_hat,v.cellAr_hat,v.cellQl_hat,v.cellQr_hat};
}
struct SavedVessel {
    std::array<std::vector<double>,12> fields;
    std::vector<double> previousArea, external;
    double a0,am,q0,qm,maxSpeed,c0d;
    int badCell;
    explicit SavedVessel(Artery& v) : a0(v.A0Star),am(v.AMStar),q0(v.Q0Star),qm(v.QMStar),
        maxSpeed(v.maxCharacteristicSpeed),c0d(v.C0D),badCell(v.badCell) {
        auto f=mutableFields(v);
        for (std::size_t i=0;i<f.size();++i) fields[i].assign(f[i].begin(),f[i].end());
        if (v.isCuff()) external.assign(v.Pext.begin(),v.Pext.end());
        if (v.visco) previousArea=v.visco->previousArea;
    }
    void restore(Artery& v) const noexcept {
        auto f=mutableFields(v);
        for (std::size_t i=0;i<f.size();++i) std::copy(fields[i].begin(),fields[i].end(),f[i].begin());
        if (v.isCuff()) std::copy(external.begin(),external.end(),v.Pext.begin());
        if (v.visco) std::copy(previousArea.begin(),previousArea.end(),v.visco->previousArea.begin());
        v.A0Star=a0; v.AMStar=am; v.Q0Star=q0; v.QMStar=qm;
        v.maxCharacteristicSpeed=maxSpeed; v.C0D=c0d; v.badCell=badCell;
    }
};
void validateConfig(const YAML::Node& cfg) {
    const auto net=cfg["network"];
    if (cfg["dissection"] || (cfg["solver"].IsMap() &&
        cfg["solver"]["scheme"].as<std::string>("")=="dissection"))
        throw std::invalid_argument("use dissection::Network for paired arterial networks");
    if (!net.IsSequence() || net.size()==0 || net.size()>INT_MAX/2)
        throw std::invalid_argument("expected nonempty network");
    if (!cfg["solver"].IsMap() || cfg["Pressurization"] || cfg["tuneWindKessel"] ||
        cfg["testCase"].as<std::string>("default")!="default")
        throw std::invalid_argument("coupling requires an ordinary network and solver map");
    std::vector<std::array<int,2>> degree(2*net.size()+1);
    std::set<std::string> labels;
    int maxId=0;
    for (const auto& v : net) {
        const auto name=v["label"].as<std::string>();
        const int sn=v["sn"].as<int>(), tn=v["tn"].as<int>();
        if (name.empty() || !labels.insert(name).second || sn==tn || sn<1 || tn<1 ||
            sn>=static_cast<int>(degree.size()) || tn>=static_cast<int>(degree.size()))
            throw std::invalid_argument("invalid vessel label or node IDs");
        if (v["tree_convolution"])
            throw std::invalid_argument("tree_convolution requires an ordinary structured-tree outlet");
        if (v["inlet_sampling"])
            throw std::invalid_argument("inlet_sampling is only available on prescribed file inlets");
        if (v["pressurization"].as<bool>(false))
            throw std::invalid_argument("coupling does not support dynamic pressurization");
        if (v["stenosis"].as<bool>(false) && !cfg["solver"]["couplingStenosis"].as<bool>(false))
            throw std::invalid_argument("stateful stenosis requires couplingStenosis opt-in");
        for (auto key : {"R_proximal","R_distal"}) {
            const double r=v[key].as<double>(0.0);
            if (!std::isfinite(r) || r<0) throw std::invalid_argument("invalid junction resistance");
        }
        ++degree[sn][1]; ++degree[tn][0]; maxId=std::max({maxId,sn,tn});
    }
    for (int id=1;id<=maxId;++id) {
        const auto [in,out]=degree[id];
        if (!((in==0 && out==1) || (in==1 && out<=3) || (in==2 && (out==1 || out==2)) || (in==3 && out==1)))
            throw std::invalid_argument("unsupported or missing topology node "+std::to_string(id));
    }
    for (const auto& v : net) {
        const int sn=v["sn"].as<int>(), tn=v["tn"].as<int>();
        if ((v["viscoelastic"].as<bool>(false) || v["phi_visco"]) &&
            v["viscoelastic_boundary"].as<std::string>("")!="interior_gradient" &&
            !cfg["solver"]["couplingElasticViscoPorts"].as<bool>(false))
            throw std::invalid_argument("viscoelastic coupling requires explicit elastic-interface opt-in");
        if ((degree[sn][0]==0 && v["inlet"].as<std::string>("")!="external") ||
            (degree[tn][1]==0 && v["outletType"].as<std::string>("")!="external"))
            throw std::invalid_argument("all terminal nodes must be explicitly external");
    }
}
// Legacy junction kernels only print some root failures. Independently
// check the actual numerical-flux states before the finite-volume update.
void auditInternalNodes(const VesselPlan& plan,const std::vector<NetNode>& nodes,double dt,double cfl,
    StepResult* receipt=nullptr) {
    if(receipt){receipt->lastJunctionTangents.clear();receipt->lastJunctionTangentsComplete=true;}
    bool record=receipt!=nullptr;
    std::size_t nodeId=0;
    for(const auto& node:nodes) {
        ++nodeId;
        if(node.boundaryType==NodeBase::COUPLED || node.boundaryType==NodeBase::STENOSIS) continue;
        std::array<JunctionFace,4> faces{};
        std::vector<JunctionLinearizationFace> linearFaces;
        std::size_t count=0;
        auto add=[&](int id,bool inlet) {
            auto& v=*plan.view().at(id);
            const int cell=inlet?0:v.M-1,face=inlet?0:v.M;
            const double sign=inlet?-1.:1.;
            const double a=inlet?v.A0Star:v.AMStar, q=sign*(inlet?v.Q0Star:v.QMStar);
            if(!std::isfinite(a) || a<=0 || !std::isfinite(q))
                throw std::runtime_error("invalid junction flux state");
            const double ai=inlet?v.cellAl_hat[cell]:v.cellAr_hat[cell];
            const double qi=sign*(inlet?v.cellQl_hat[cell]:v.cellQr_hat[cell]);
            const double c=v.getWaveSpeed(a,v.A0Interface[face],v.betaInterface[face],v.rho);
            const double p=v.getPressure(a,v.A0Interface[face],v.betaInterface[face],v.boundaryOffset(cell),v.Pdiastole);
            const double r=node.boundaryType==NodeBase::JUNCTIONRESISTANCE?(inlet?v.R_proximal:v.R_distal):0.;
            const double head=(p-r*q)/v.rho+0.5*(q/a)*(q/a);
            const double speed=std::abs(q/a)+c;
            if(!std::isfinite(speed) || speed<=0 || dt>cfl*v.dx/speed)
                throw std::runtime_error("internal junction face CFL violation");
            faces.at(count++)={a,q,c,q/a+v.characteristic(a,face),qi/ai+v.characteristic(ai,face),head};
            if(record){
                const double ci=v.getWaveSpeed(ai,v.A0Interface[face],v.betaInterface[face],v.rho);
                try{
                    // For venous faces differentiate the very quadrature
                    // used by the native nonlinear root, not its continuum
                    // wave-speed approximation. A switching panel is a
                    // tangent refusal, never a physical trial failure.
                    const double s=v.isVein()?arterial_tangent::invariant(v,{a,a},face).d:c;
                    if(!std::isfinite(s)||s<=0.)throw arterial_tangent::Unavailable{};
                    linearFaces.push_back({faces[count-1],v.rho,r,ai,qi,ci,v.name,
                                           inlet?End::inlet:End::outlet,s});
                }catch(const arterial_tangent::Unavailable&){
                    receipt->lastJunctionTangents.clear();receipt->lastJunctionTangentsComplete=false;record=false;
                }
            }
        };
        for(int id:node.fatherArteries) add(id,false);
        for(int id:node.daughterArteries) add(id,true);
        auditJunction(std::span<const JunctionFace>(faces.data(),count));
        if(record)try{
            receipt->lastJunctionTangents.push_back(linearizeJunction(nodeId,std::move(linearFaces)));
        }catch(const std::runtime_error&){
            receipt->lastJunctionTangents.clear();receipt->lastJunctionTangentsComplete=false;record=false;
        }
    }
}
// Both native tangent paths consume the same implicit junction response.
// A frozen viscous pressure increment dP changes the common head by
// dP/rho at fixed area and characteristic. Absorb it in the linear
// solve using dw_eff = dw + (s-u)/(c^2-u^2) dP/rho, then correct dA
// to recover the original w. Here s = A dI/dA. The primal solve and the
// reported Jacobian with respect to w alone retain their usual meaning.
template<class Set>
void propagateJunction(const std::vector<Artery*>& vessels,
                       const std::vector<arterial_tangent::Step>& shadow,
                       const JunctionTangent& receipt, Set&& set) {
    namespace ad=arterial_tangent;
    const auto n=receipt.faces.size();
    if(n<2 || n>4) throw ad::Unavailable{};
    std::array<double,4> dw{},areaCorrection{};
    std::array<std::size_t,4> ids{};
    std::array<int,4> ends{};
    for(std::size_t k=0;k<n;++k) {
        const auto& f=receipt.faces[k];
        const auto it=std::find_if(vessels.begin(),vessels.end(),
            [&](const auto* v){return v->name==f.vessel;});
        if(it==vessels.end()) throw ad::Unavailable{};
        ids[k]=static_cast<std::size_t>(it-vessels.begin());
        const auto& v=**it;
        const auto& s=shadow[ids[k]];
        const int e=ends[k]=f.end==End::outlet?1:0,face=e?v.M:0,cell=e?v.M-1:0;
        const double sign=e?1.:-1.;
        const auto ai=e?s.ar[cell]:s.al[cell],qi=e?s.qr[cell]:s.ql[cell];
        if(!ad::close(ai.v,f.interiorArea,1e-15) ||
           !ad::close(sign*qi.v,f.interiorOutflow,1e-13)) throw ad::Unavailable{};
        dw[k]=(sign*qi/ai+ad::invariant(v,ai,face)).d;
        if(s.endStress[e].d!=0.) {
            const auto& z=f.state;
            const double u=z.outflow/z.area,c=z.waveSpeed;
            const double slope=f.characteristicSlope==0.?c:f.characteristicSlope;
            const double scale=s.endStress[e].d/(f.rho*(c-u)*(c+u));
            dw[k]+=(slope-u)*scale;
            areaCorrection[k]=-z.area*scale;
        }
    }
    for(std::size_t k=0;k<n;++k) {
        double da=0.,dq=0.;
        for(std::size_t l=0;l<n;++l) {
            da+=receipt.area[k][l]*dw[l];
            dq+=receipt.outflow[k][l]*dw[l];
        }
        const auto& z=receipt.faces[k].state;
        set(ids[k],ends[k],ad::Boundary{ad::checked({z.area,da+areaCorrection[k]}),
                                        ad::checked({z.outflow,dq}),true});
    }
}

// Read-only characteristic sampling: a rejected Newton stencil must not publish a face.
PortSample samplePort(Artery& v, End end, const PortCommand& command) {
    const bool inlet=end==End::inlet;
    const int face=inlet?0:v.M, cell=inlet?0:v.M-1;
    const double a=inlet?v.cellAl_hat[cell]:v.cellAr_hat[cell];
    const double q=inlet?v.cellQl_hat[cell]:v.cellQr_hat[cell];
    const auto invariant=[&](double x){return v.characteristic(x,face);};
    const auto speed=[&](double x){return v.getWaveSpeed(x,v.A0Interface[face],v.betaInterface[face],v.rho);};
    const auto pressure=[&](double x){return v.getPressure(x,v.A0Interface[face],v.betaInterface[face],v.boundaryOffset(cell),v.Pdiastole);};
    const auto inverse=[&](double p){return v.getAfromP(p,v.A0Interface[face],v.betaInterface[face],v.boundaryOffset(cell),v.Pdiastole);};
    const auto inverseInvariant=[&](double x){
        if(v.isVein())return vein::areaFromInvariant(x,v.A0Interface[face],v.betaInterface[face],v.rho);
        const double c=x/4.+v.c0Interface[face];
        if(!std::isfinite(c)||c<=0)throw std::runtime_error("invalid arterial absorbing invariant");
        return v.getAfromC(c,v.A0Interface[face],v.betaInterface[face],v.rho);
    };
    const auto result=command.control==Control::absorbing?
        solveAbsorbingPort(end,command.value,a,q,v.rho,invariant,speed,pressure,inverse,inverseInvariant):
        command.control==Control::impedance?
        solveImpedancePort(end,command.value,command.impedance,a,q,v.rho,invariant,speed,pressure):
        solvePort(end,command.control,command.value,a,q,v.rho,invariant,speed,pressure,inverse);
    return result;
}
PortSample resolve(Artery& v, End end, const PortCommand& command) {
    const auto result=samplePort(v,end,command);
    const double axial=axialSign(end)*result.outflow;
    if (end==End::inlet) { v.A0Star=result.area; v.Q0Star=axial; }
    else { v.AMStar=result.area; v.QMStar=axial; }
    return result;
}
// Independent audit against reconstructed states and actual native tube law.
// In contrast to a plain junction, the head difference is NOT zero.
void auditStenosis(const Artery& up,const Artery& down,const NetNode& n,
                   const StenosisSample& sample,double h,double cfl) {
    const auto checkFace=[&](const Artery& v,bool inlet,const PortSample& face) {
        const int k=inlet?0:v.M-1,j=inlet?0:v.M;
        const double ai=inlet?v.cellAl_hat[k]:v.cellAr_hat[k];
        const double qi=(inlet?-1.:1.)*(inlet?v.cellQl_hat[k]:v.cellQr_hat[k]);
        const double a=face.area,q=face.outflow;
        const double c=v.getWaveSpeed(a,v.A0Interface[j],v.betaInterface[j],v.rho);
        const double p=v.getPressure(a,v.A0Interface[j],v.betaInterface[j],v.Pext[k],v.Pdiastole);
        const double w=q/a+v.characteristic(a,j),wi=qi/ai+v.characteristic(ai,j);
        if(!std::isfinite(a)||a<=0.||!std::isfinite(q)||!std::isfinite(c)||c<=0.||
           !std::isfinite(p)||!std::isfinite(w)||!std::isfinite(wi)||
           std::abs(q/a)>=c||h>cfl*v.dx/(std::abs(q/a)+c)||
           std::abs(w-wi)>1e-9+1e-10*std::max(std::abs(w),std::abs(wi))||
           std::abs(p-face.pressure)>1e-8+1e-12*std::abs(p)||
           std::abs(c-face.waveSpeed)>1e-12*std::max(1.,c))
            throw std::runtime_error("stenosis face characteristic, material or CFL audit failed");
        return p+.5*v.rho*(q/a)*(q/a);
    };
    const double q=sample.flow,old=n.Qold;
    if(sample.upstream.outflow!=q||sample.downstream.outflow!=-q||
       sample.previousFlow!=old||sample.dt!=h)
        throw std::runtime_error("stenosis mass or history audit failed");
    const double hu=checkFace(up,false,sample.upstream),hd=checkFace(down,true,sample.downstream);
    const double drop=hu-hd;
    const double resistive=n.coef1*q+n.coef2*std::copysign(q*q,q);
    const double inertial=n.coef3*(q-old)/h;
    const double expected=resistive+inertial;
    const double residual=drop-expected;
    const double cu=up.getWaveSpeed(sample.upstream.area,up.A0Interface[up.M],up.betaInterface[up.M],up.rho);
    const double cd=down.getWaveSpeed(sample.downstream.area,down.A0Interface[0],down.betaInterface[0],down.rho);
    const double tangent=-(up.rho*(cu/sample.upstream.area+cd/sample.downstream.area)+
                           n.coef1+2.*n.coef2*std::abs(q)+n.coef3/h);
    const auto close=[](double a,double b,double atol,double rtol) {
        return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=atol+rtol*std::max(std::abs(a),std::abs(b));
    };
    if(!close(drop,expected,2e-6,2e-10))
        throw std::runtime_error("stenosis independent total-pressure audit failed");
    // Verify every diagnostic returned by the local solver against the
    // independently reconstructed native wall law and configured coefficients.
    if(!close(sample.headDrop,drop,2e-6,2e-10)||
       !close(sample.resistiveDrop,resistive,1e-10,1e-12)||
       !close(sample.inertialDrop,inertial,1e-10,1e-12)||
       std::abs(sample.residual-residual)>1e-7+1e-10*std::max({std::abs(drop),std::abs(resistive),std::abs(inertial)})||
       !close(sample.residualDerivative,tangent,1e-8,1e-12)||tangent>=0.)
        throw std::runtime_error("stenosis residual or analytic tangent audit failed");
    const double dissipated=h*q*resistive;
    const double storage=.5*n.coef3*(q*q-old*old);
    const double defect=.5*n.coef3*(q-old)*(q-old);
    if(!close(sample.dissipatedWork,dissipated,1e-18,1e-10)||
       !close(sample.storageChange,storage,1e-18,1e-10)||
       !close(sample.backwardEulerDefect,defect,1e-18,1e-10))
        throw std::runtime_error("stenosis energy component audit failed");
    const double work=h*q*drop;
    const double ledger=sample.dissipatedWork+sample.storageChange+sample.backwardEulerDefect;
    if(!std::isfinite(work)||!std::isfinite(ledger)||sample.dissipatedWork<0.||
       sample.backwardEulerDefect<0.||
       std::abs(work-ledger)>1e-18+std::abs(h*q)*(2e-6+2e-10*std::max(std::abs(drop),std::abs(expected))))
        throw std::runtime_error("stenosis discrete work audit failed");
}
// Correct the mixed-unit legacy junction solve on its original subcritical
// outgoing characteristics. In outward coordinates, dH/dQ = -c/A-R/rho
// for H=p/rho+u^2/2-R*Q/rho. Solve the common-head Newton step using
// diagonal admittances, with mass as an exact equation, not a small row in
// a dimensionally unscaled system. No changes to the standalone solver.
void refineInternalNodes(const VesselPlan& plan,const std::vector<NetNode>& nodes,
                         std::span<const unsigned char> active={}) {
    for(std::size_t k=0;k<nodes.size();++k) {
        const auto& node=nodes[k];
        if((!active.empty()&&!active[k])||node.boundaryType==NodeBase::COUPLED||node.boundaryType==NodeBase::STENOSIS)continue;
        struct Link {Artery* v;End end;double r,q;};
        std::array<Link,4> links{};std::size_t n=0;
        auto add=[&](int id,End end) {
            auto& v=*plan.view().at(id);const bool inlet=end==End::inlet;
            const double r=node.boundaryType==NodeBase::JUNCTIONRESISTANCE?(inlet?v.R_proximal:v.R_distal):0.;
            links.at(n++)={&v,end,r,axialSign(end)*(inlet?v.Q0Star:v.QMStar)};
        };
        for(int id:node.fatherArteries)add(id,End::outlet);
        for(int id:node.daughterArteries)add(id,End::inlet);
        if(n<2)throw std::logic_error("invalid internal junction degree");
        std::array<double,4> q{},head{},admittance{};
        double mass=0,scale=0;
        for(std::size_t j=0;j<n;++j){q[j]=links[j].q;mass+=q[j];scale+=std::abs(q[j]);}
        const auto massTolerance=[](double qscale){return 1e-18+1e-12*qscale;};
        // Already-qualified legacy fluxes need no correction.
        if(std::isfinite(mass)&&std::isfinite(scale)&&std::abs(mass)<=massTolerance(scale))continue;
        auto evaluate=[&](const std::array<double,4>& flow) {
            double total=0,flowScale=0;
            for(std::size_t j=0;j<n;++j){
                const auto& l=links[j];const auto f=resolve(*l.v,l.end,{0,Control::outflow,flow[j]});
                const double u=flow[j]/f.area;
                head[j]=(f.pressure-l.r*flow[j])/l.v->rho+.5*u*u;
                admittance[j]=1./(f.waveSpeed/f.area+l.r/l.v->rho);
                if(!std::isfinite(head[j])||!std::isfinite(admittance[j])||admittance[j]<=0)throw std::runtime_error("invalid junction admittance");
                total+=flow[j];flowScale+=std::abs(flow[j]);
            }
            const auto [lo,hi]=std::minmax_element(head.begin(),head.begin()+n);
            const double htol=1e-10+1e-11*std::max(std::abs(*lo),std::abs(*hi));
            return std::max(std::abs(total)/massTolerance(flowScale),(*hi-*lo)/htol);
        };
        double residual=evaluate(q);
        for(int iter=0;residual>1. && iter<12;++iter){
            // Shift the common-head unknown by head[0] to avoid loss of
            // significance when the pressure offset dwarfs the corrections.
            long double sum=0,weights=0;
            for(std::size_t j=0;j<n;++j){sum+=q[j]+static_cast<long double>(admittance[j])*(head[j]-head[0]);weights+=admittance[j];}
            const double dh=static_cast<double>(sum/weights);std::array<double,4> dq{};
            for(std::size_t j=0;j<n;++j)dq[j]=admittance[j]*((head[j]-head[0])-dh);
            bool accepted=false;
            for(int ls=0;ls<16;++ls){auto candidate=q;
                for(std::size_t j=0;j<n;++j)candidate[j]+=std::ldexp(dq[j],-ls);
                try{const double next=evaluate(candidate);if(next<residual){q=candidate;residual=next;accepted=true;break;}}
                catch(const std::runtime_error&){}
            }
            if(!accepted)throw std::runtime_error("conservative junction refinement failed");
        }
        if(residual>1.)throw std::runtime_error("conservative junction refinement iteration limit");
        // The last successful evaluate published the actual face states.
    }
}
// No approximate cache key: identical reconstructed A/Q inputs and already
// audited face outputs must survive bit for bit. Material and topology are
// immutable in the qualified elastic LTS path. Legacy junction kernels have
// no time/history dependence for NONE or JUNCTIONRESISTANCE (no transport).
struct JunctionKey {
    std::array<std::uint64_t,16> bits{};
    bool operator==(const JunctionKey&) const = default;
};
bool reusableJunction(const NetNode& node) {
    return (node.boundaryType==NodeBase::NONE||node.boundaryType==NodeBase::JUNCTIONRESISTANCE)&&
           (node.nodeType==NodeBase::CONJUNCTIONS||node.nodeType==NodeBase::BIFURCATIONS||
            node.nodeType==NodeBase::TRIFURCATIONS||node.nodeType==NodeBase::ANASTOMOSIS);
}
JunctionKey junctionKey(const VesselPlan& plan,const NetNode& node) {
    JunctionKey key;std::size_t n=0;
    auto add=[&](int id,bool inlet) {
        const auto& v=*plan.view().at(id);const int cell=inlet?0:v.M-1;
        for(double x:{inlet?v.cellAl_hat[cell]:v.cellAr_hat[cell],
                      inlet?v.cellQl_hat[cell]:v.cellQr_hat[cell],
                      inlet?v.A0Star:v.AMStar,inlet?v.Q0Star:v.QMStar}) {
            if(!std::isfinite(x))throw std::runtime_error("nonfinite junction cache state");
            key.bits.at(n++)=std::bit_cast<std::uint64_t>(x);
        }
    };
    for(int id:node.fatherArteries)add(id,false);
    for(int id:node.daughterArteries)add(id,true);
    return key;
}
} // namespace

struct CoupledNetwork::Impl {
    YAML::Node configuration;
    std::string identity;
    struct InternalValve {std::size_t node; int upstream,downstream; ValveLaw law;};
    std::vector<InternalValve> valves;
    std::vector<std::size_t> stenoses; // indices into immutable nodes
    std::vector<unsigned char> legacyActive; // empty when no stateful nodes
    std::unique_ptr<VesselPlan> plan;
    std::optional<shockfv::Options> shockMethod;
    std::unique_ptr<CuffDriver> cuff;
    std::unique_ptr<jrs::Driver> junctions;
    std::vector<NetNode> nodes;
    std::vector<PortInfo> ports;
    std::vector<int> vesselIds;
    TimeInfo clock{};
    double acceptedVolume=0, acceptedDt=0;
    bool parallel=false, conservativeJunctions=false, reuseLocalJunctions=false;
    struct Trial {
        std::vector<SavedVessel> saved;
        JunctionHistory history;
        TimeInfo next{};
        double volume=0, maxDt=0;
    };
    std::optional<Trial> trial;
    double currentVolume() const {
        long double volume=0;
        for (auto* v : plan->view()) for (double a : v->Aold) volume+=static_cast<long double>(a)*v->dx;
        const double result=static_cast<double>(volume);
        if (!std::isfinite(result) || result<=0) throw std::runtime_error("invalid network volume");
        return result;
    }
    double limit() const {
        const double dt=clock.CFL*getMinDtGlobal(plan->data(),static_cast<int>(plan->view().size()));
        if (!std::isfinite(dt) || dt<=0) throw std::runtime_error("invalid committed CFL limit");
        return dt;
    }
    explicit Impl(const YAML::Node& config):configuration(YAML::Clone(config)),identity(YAML::Dump(configuration)) {
#if defined(USE_TRANSPORT) || defined(USE_ADIOS2)
        throw std::invalid_argument("transactional adapter requires transport and ADIOS2 disabled");
#endif
        validateConfig(config);
        shockMethod=shockfv::options(config);
        if(config["circulation"])
            throw std::invalid_argument("native circulation requires the shock CLI driver");
        if(shockMethod&&config["solver"]["shockTracer"].as<bool>(false))
            throw std::invalid_argument("shockTracer requires CLI terminal concentrations");
        parallel=config["solver"]["couplingParallel"].as<bool>(false);
        conservativeJunctions=config["solver"]["couplingConservativeJunctions"].as<bool>(false);
        reuseLocalJunctions=config["solver"]["couplingReuseLocalJunctions"].as<bool>(false);
        clock.Period=config["solver"]["Period"].as<double>(1.0);
        clock.CFL=config["solver"]["Ccfl"].as<double>(0.9);
        if(shockMethod)clock.CFL=shockMethod->cfl;
        if (!std::isfinite(clock.Period) || clock.Period<=0 || !std::isfinite(clock.CFL) ||
            clock.CFL<=0 || clock.CFL>1)
            throw std::invalid_argument("invalid coupling clock");
        clock.tmstps=1; // external ports have no fixed-period history
        makeTopology(config["network"],nodes);
        setJunctionsType(config,nodes);
        plan=std::make_unique<VesselPlan>(config);
        for(const auto* v:plan->view()) if(v->visco) {
            for(double cv:v->visco->Cv) if(!std::isfinite(cv) || cv<0)
                throw std::invalid_argument("invalid viscoelastic diffusion coefficient in coupling");
        }
        for (std::size_t i=0;i<nodes.size();++i) {
            auto& n=nodes[i];
            if (n.nodeType!=NodeBase::INLET && n.nodeType!=NodeBase::OUTLET) continue;
            const bool inlet=n.nodeType==NodeBase::INLET;
            const int v=inlet?n.daughterArteries.front():n.fatherArteries.front();
            n.boundaryType=NodeBase::COUPLED;
            vesselIds.push_back(v);
            ports.push_back({i+1,plan->view()[v]->name,inlet?End::inlet:End::outlet});
        }
        if (ports.empty()) throw std::invalid_argument("no external ports");
        for(std::size_t k=0;k<nodes.size();++k) {
            const auto& n=nodes[k];
            if(n.boundaryType!=NodeBase::STENOSIS)continue;
            if(n.nodeType!=NodeBase::CONJUNCTIONS||n.fatherArteries.size()!=1||n.daughterArteries.size()!=1)
                throw std::invalid_argument("stenosis requires one parent and one daughter");
            const auto& up=*plan->view().at(n.fatherArteries.front());
            const auto& down=*plan->view().at(n.daughterArteries.front());
            if(up.isVein()||down.isVein()||up.visco||down.visco||up.rho!=down.rho)
                throw std::invalid_argument("coupled stenosis requires equal-density elastic arteries");
            StenosisLaw{n.coef1,n.coef2,n.coef3}.validate();
            if(legacyActive.empty())legacyActive.assign(nodes.size(),1);
            legacyActive[k]=0;
            stenoses.push_back(k);
        }
        const auto definitions=config["venousValves"];
        if(definitions) {
            if(!definitions.IsSequence())throw std::invalid_argument("venousValves must be a sequence");
            std::set<std::size_t> used;
            for(const auto& def:definitions) {
                if(!def.IsMap()||!def["node"]||!def["resistance"]||!def["crackingPressure"])
                    throw std::invalid_argument("valve requires node, resistance and crackingPressure");
                for(const auto& key:def) {
                    const auto name=key.first.as<std::string>();
                    if(name!="node"&&name!="resistance"&&name!="crackingPressure")
                        throw std::invalid_argument("unknown venous valve field: "+name);
                }
                const auto id=def["node"].as<std::size_t>();
                if(id==0||id>nodes.size()||!used.insert(id).second)
                    throw std::invalid_argument("invalid or duplicate valve node");
                auto& n=nodes[id-1];
                if(n.nodeType!=NodeBase::CONJUNCTIONS||n.boundaryType!=NodeBase::NONE)
                    throw std::invalid_argument("valve requires a plain one-parent one-daughter junction");
                const int up=n.fatherArteries.front(),down=n.daughterArteries.front();
                const auto& a=*plan->view()[up]; const auto& b=*plan->view()[down];
                if(!a.isVein()||!b.isVein()||a.rho!=b.rho||a.visco||b.visco)
                    throw std::invalid_argument("valve currently requires two elastic veins with equal density");
                ValveLaw law{def["resistance"].as<double>(),def["crackingPressure"].as<double>()};law.validate();
                valves.push_back({id,up,down,law});
                // Internal node is now solved by the valve boundary callback,
                // rather than the legacy total-head junction kernel.
                n.boundaryType=NodeBase::COUPLED;
            }
        }
        cuff=std::make_unique<CuffDriver>(config,plan->view());
        if(shockMethod){
            auto c=YAML::Clone(config);
            c["solver"]["junctionRiemann"]=true;
            junctions=std::make_unique<jrs::Driver>(c,plan->view(),nodes);
        }else junctions=std::make_unique<jrs::Driver>(config,plan->view(),nodes);
        acceptedVolume=currentVolume(); acceptedDt=limit();
    }
};
CoupledNetwork::CoupledNetwork(const YAML::Node& config) : impl(std::make_unique<Impl>(config)) {}
CoupledNetwork::~CoupledNetwork()=default;
const std::vector<PortInfo>& CoupledNetwork::ports() const noexcept { return impl->ports; }
double CoupledNetwork::time() const noexcept { return impl->clock.tstart; }
double CoupledNetwork::volume() const noexcept { return impl->acceptedVolume; }
double CoupledNetwork::maxDt() const noexcept { return impl->acceptedDt; }
bool CoupledNetwork::hasTrial() const noexcept { return impl->trial.has_value(); }
std::unique_ptr<CoupledNetwork> CoupledNetwork::cloneCommitted() const {
    if(hasTrial())throw std::logic_error("clone requires accepted 1D state");
    auto result=std::make_unique<CoupledNetwork>(impl->configuration);
    auto& dst=*result->impl; const auto& src=*impl;
    if(dst.plan->view().size()!=src.plan->view().size())throw std::logic_error("clone topology mismatch");
    for(std::size_t k=0;k<src.plan->view().size();++k) {
        SavedVessel saved(*src.plan->view()[k]);saved.restore(*dst.plan->view()[k]);
    }
    if(!JunctionHistory::capture(src.nodes).restore(dst.nodes))
        throw std::logic_error("clone junction history topology mismatch");
    dst.clock=src.clock;dst.acceptedVolume=src.acceptedVolume;dst.acceptedDt=src.acceptedDt;
    return result;
}
std::string CoupledNetwork::checkpointCommitted() const {
    if(hasTrial())throw std::logic_error("checkpoint requires accepted 1D state");
    const auto& i=*impl;
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto history=JunctionHistory::capture(i.nodes);
    out<<"EON1D "<<history.checkpointVersion()<<' '<<std::quoted(i.identity)<<' '<<i.clock.tstart<<' '<<i.clock.dt<<' '<<i.clock.step
       <<' '<<i.acceptedVolume<<' '<<i.acceptedDt<<' '<<i.plan->view().size()<<' ';
    auto scalar=[&](double v){if(!std::isfinite(v))throw std::runtime_error("nonfinite 1D checkpoint field");out<<v<<' ';};
    auto vec=[&](const Vector& v){out<<v.size()<<' ';for(double x:v)scalar(x);};
    for(auto* vessel:i.plan->view()) {
        SavedVessel s(*vessel);out<<std::quoted(vessel->name)<<' ';
        for(const auto& v:s.fields)vec(v);
        vec(s.previousArea);
        for(double x:{s.a0,s.am,s.q0,s.qm,s.maxSpeed,s.c0d})scalar(x);
        out<<s.badCell<<' ';
    }
    history.write(out);
    return out.str();
}
void CoupledNetwork::restoreCommitted(const std::string& payload) {
    if(hasTrial())throw std::logic_error("restore requires accepted 1D state");
    std::istringstream in(payload);in.imbue(std::locale::classic());
    auto candidate=std::make_unique<Impl>(impl->configuration);auto& i=*candidate;
    const auto layout=JunctionHistory::capture(i.nodes);
    std::string tag,identity;int version=0;std::size_t count=0;
    double time=0,dt=0,volume=0,limit=0;std::uint64_t step=0;
    if(!(in>>tag>>version>>std::quoted(identity)>>time>>dt>>step>>volume>>limit>>count)||
       tag!="EON1D"||version!=layout.checkpointVersion()||identity!=i.identity||count!=i.plan->view().size()||
       !std::isfinite(time)||time<0||!std::isfinite(dt)||dt<0||dt>time||
       !std::isfinite(volume)||volume<=0||!std::isfinite(limit)||limit<=0||
       (step==0&&(time!=0||dt!=0))||(step>0&&(!(time>0)||!(dt>0))))
        throw std::invalid_argument("incompatible 1D checkpoint");
    auto scalar=[&](double& v){if(!(in>>v)||!std::isfinite(v))throw std::invalid_argument("invalid checkpoint field");};
    auto vec=[&](Vector& v){std::size_t n=0;if(!(in>>n)||n!=v.size())throw std::invalid_argument("checkpoint field shape mismatch");for(double& x:v)scalar(x);};
    for(auto* vessel:i.plan->view()) {
        SavedVessel s(*vessel);std::string label;
        if(!(in>>std::quoted(label))||label!=vessel->name)throw std::invalid_argument("checkpoint vessel mismatch");
        for(auto& v:s.fields)vec(v);
        vec(s.previousArea);
        for(double* x:{&s.a0,&s.am,&s.q0,&s.qm,&s.maxSpeed,&s.c0d})scalar(*x);
        if(!(in>>s.badCell)||s.badCell!=-1||s.a0<=0||s.am<=0||s.maxSpeed<=0||s.c0d<=0||
           std::any_of(s.fields[0].begin(),s.fields[0].end(),[](double x){return x<=0;})||
           std::any_of(s.previousArea.begin(),s.previousArea.end(),[](double x){return x<=0;}))
            throw std::invalid_argument("invalid accepted 1D state");
        // Independent physical consistency check: do not trust a saved CFL cache.
        double maxSpeed=0;
        auto consistent=[](double a,double b){return std::isfinite(a)&&std::isfinite(b)&&
            std::abs(a-b)<=1e-12*std::max({1.,std::abs(a),std::abs(b)});};
        for(int j=0;j<vessel->M;++j) {
            const double u=s.fields[1][j]/s.fields[0][j];
            const double c=vessel->getWaveSpeed(s.fields[0][j],vessel->A0[j],vessel->beta[j],vessel->rho);
            if(c<=0||!consistent(u,s.fields[2][j])||!consistent(c,s.fields[3][j]))
                throw std::invalid_argument("checkpoint velocity or wave speed mismatch");
            maxSpeed=std::max(maxSpeed,std::abs(u)+c);
        }
        if(!consistent(maxSpeed,s.maxSpeed))throw std::invalid_argument("checkpoint speed bound mismatch");
        s.restore(*vessel);
    }
    if(!layout.empty()) {
        const auto history=JunctionHistory::read(in,layout);
        // Qold is the previous accepted upstream numerical face flow.
        // Reject an internally inconsistent restart before publishing it.
        for(const auto& e:history.entries()) {
            const auto& node=i.nodes.at(e.node-1);
            const auto& up=*i.plan->view().at(node.fatherArteries.at(0));
            if((step==0&&e.flow!=0.)||(step>0&&e.flow!=up.QMStar))
                throw std::invalid_argument("stenosis checkpoint history/face mismatch");
        }
        if(!history.restore(i.nodes))throw std::invalid_argument("checkpoint junction history mismatch");
    }
    in>>std::ws;if(!in.eof())throw std::invalid_argument("trailing 1D checkpoint data");
    i.clock.tstart=time;i.clock.dt=dt;i.clock.step=step;
    // The bladder is algebraic. Reconstruct Pext from the accepted time,
    // immutable reference volumes and restored areas, never stale trial data.
    if (i.cuff->enabled()) i.cuff->apply(time);
    if(volume!=i.currentVolume()||limit!=i.limit())throw std::invalid_argument("checkpoint inventory or CFL mismatch");
    i.acceptedVolume=volume;i.acceptedDt=limit;i.plan->validateState(i.clock);
    impl.swap(candidate);
}
std::vector<VesselSnapshot> CoupledNetwork::committedFields() const {
    if(hasTrial())throw std::logic_error("rollback or commit before sampling committed fields");
    return sampleFields();
}
std::vector<VesselSnapshot> CoupledNetwork::trialFields() const {
    if(!hasTrial())throw std::logic_error("trial fields require a pending trial");
    return sampleFields();
}
std::vector<VesselSnapshot> CoupledNetwork::sampleFields() const {
    std::vector<VesselSnapshot> snapshots;snapshots.reserve(impl->plan->view().size());
    const double dt=impl->trial ? impl->trial->next.dt : impl->clock.dt;
    for(const auto* v:impl->plan->view()) {
        VesselSnapshot s{v->name,Vector(v->Aold.begin(),v->Aold.end()),Vector(v->Qold.begin(),v->Qold.end()),{},
                         Vector(v->x0.begin(),v->x0.end()),{},{},{}};
        if(s.positionM.size()!=s.area.size())throw std::logic_error("committed field coordinate mismatch");
        if(v->visco) {
            s.previousArea=v->visco->previousArea;
            s.viscoelasticPressurePa.reserve(s.area.size());
            for(int k=0;k<v->M;++k) {
                const double p=v->pressureAt(k,dt);
                if(!std::isfinite(p)||!std::isfinite(s.positionM[k]))
                    throw std::runtime_error("nonfinite viscoelastic field");
                s.viscoelasticPressurePa.push_back(p);
            }
        } else {
            s.staticPressurePa.reserve(s.area.size());
            s.waveSpeedMPerS.reserve(s.area.size());
            for(std::size_t k=0;k<s.area.size();++k){
                const double p=v->getPressure(s.area[k],v->A0[k],v->beta[k],v->Pext[k],v->Pdiastole);
                if(!std::isfinite(p)||!std::isfinite(s.positionM[k]))throw std::runtime_error("nonfinite committed field");
                const double c=v->getWaveSpeed(s.area[k],v->A0[k],v->beta[k],v->rho);
                if(!(c>0.)||!std::isfinite(c))throw std::runtime_error("invalid elastic wave speed");
                s.staticPressurePa.push_back(p);
                s.waveSpeedMPerS.push_back(c);
            }
        }
        snapshots.push_back(std::move(s));
    }
    return snapshots;
}
void CoupledNetwork::rollback() noexcept {
    auto& i=*impl;
    if (!i.trial) return;
    for (std::size_t v=0;v<i.trial->saved.size();++v) i.trial->saved[v].restore(*i.plan->view()[v]);
    if(!i.trial->history.restore(i.nodes))std::terminate(); // immutable topology invariant
    i.trial.reset();
}
void CoupledNetwork::commit() {
    if (!hasTrial()) throw std::logic_error("no trial to commit");
    commitPrepared();
}
void CoupledNetwork::commitPrepared() noexcept {
    auto& i=*impl;
    if (!i.trial) std::terminate();
    i.clock=i.trial->next; i.acceptedVolume=i.trial->volume; i.acceptedDt=i.trial->maxDt;
    i.trial.reset();
}
bool CoupledNetwork::supportsFixedFields()const noexcept{
#if defined(HREATS_HLL_ALGEBRA) || defined(USE_TRANSPORT)
    return false;
#else
    const auto& i=*impl;
    // Never substitute the smooth Hancock derivative for an active
    // discontinuity, local valve, dynamic lesion, or stateful boundary.
    if(i.shockMethod || i.plan->accelerator() || !i.valves.empty() || !i.stenoses.empty() || i.cuff->enabled() ||
       i.junctions->enabled() || i.conservativeJunctions) return false;
    if(i.plan->view().empty()||i.ports.empty()||i.ports.size()>64)return false;
    std::size_t cells=0;
    for(const auto* v:i.plan->view()){
        if(v->M<2||static_cast<std::size_t>(v->M)>100000-cells)return false;
        cells+=static_cast<std::size_t>(v->M);
    }
    return cells>0;
#endif
}
// Install only physical cells and derived CFL data. The caller retains
// its own trial/history bookkeeping, reconstruction and native face roots.
static void installFixedCells(Artery& v,const Vector& x,std::size_t offset,std::size_t cells){
    double speed=0.;
    for(int k=0;k<v.M;++k){
        const double a=x[offset+k],q=x[cells+offset+k];
        if(!(a>0.)||!std::isfinite(a)||!std::isfinite(q))
            throw std::runtime_error("Invalid arbitrary fixed-field cell");
        v.Aold[k]=a;v.Qold[k]=q;v.U[k]=q/a;
        v.c[k]=v.getWaveSpeed(a,v.A0[k],v.beta[k],v.rho);
        const double wave=std::abs(v.U[k])+v.c[k];
        if(!std::isfinite(wave)||!(wave>0.))throw std::runtime_error("Invalid fixed-field characteristic speed");
        speed=std::max(speed,wave);
    }
    v.maxCharacteristicSpeed=speed;v.badCell=-1;
}
FixedFieldStep CoupledNetwork::fixedFieldStep(double dt,const Vector& previous,const Vector& pressure,
    const Vector& previousDirection,const Vector& pressureDirection,double fraction)const{
    if(hasTrial()||!supportsFixedFields()||!std::isfinite(dt)||dt<=0.||
       !std::isfinite(fraction)||fraction<=0.||fraction>1.)
        throw std::invalid_argument("Unsupported fixed-field native 1D step");
    const auto& i=*impl;
    const auto& vessels=i.plan->view();
    // Preserve the existing fast arbitrary-field path for the qualified
    // single arterial tube. General networks use actual native junction
    // roots at the candidate predecessor, then differentiate the local
    // flux map with the audited implicit junction response.
    if(vessels.size()!=1||vessels.front()->isVein()||i.ports.size()!=2||
       i.ports[0].end!=End::inlet||i.ports[1].end!=End::outlet){
        namespace ad=arterial_tangent;
        const auto nv=vessels.size(),np=i.ports.size();
        std::vector<std::size_t> offsets{0};
        for(const auto* v:vessels)offsets.push_back(offsets.back()+v->M);
        const auto cells=offsets.back();
        finiteVector(previous,2*cells);finiteVector(previousDirection,2*cells);
        finiteVector(pressure,np);finiteVector(pressureDirection,np);
        auto candidate=cloneCommitted();
        auto& native=*candidate->impl;
        try{
            for(std::size_t k=0;k<nv;++k)
                installFixedCells(*native.plan->view()[k],previous,offsets[k],cells);
            native.acceptedVolume=native.currentVolume();native.acceptedDt=native.limit();
            if(dt>fraction*native.acceptedDt)throw ad::Unavailable{};
            std::vector<ad::Step> shadow;shadow.reserve(nv);
            for(std::size_t k=0;k<nv;++k){
                const auto& v=*vessels[k];
                std::vector<ad::Dual> a(v.M),q(v.M);
                for(int j=0;j<v.M;++j){
                    const auto id=offsets[k]+j;
                    a[j]={previous[id],previousDirection[id]};
                    q[j]={previous[cells+id],previousDirection[cells+id]};
                }
                shadow.push_back(ad::predict_fields(v,a,q,{dt,0.},true));
            }
            std::vector<PortCommand> commands;
            for(std::size_t k=0;k<np;++k)
                commands.push_back({i.ports[k].node,Control::pressure,pressure[k]});
            // One explicit native FV step on a private candidate, no
            // subcycling or condensed window solve. Request root receipts
            // without computing the unused full port tangent columns.
            const auto result=candidate->trialImpl(dt,commands,false,1.,1,false,nullptr,true);
            if(!result.lastJunctionTangentsComplete||result.ports.size()!=np)
                throw ad::Unavailable{};
            std::vector<std::array<ad::Boundary,2>> boundary(nv);
            auto set=[&](std::size_t k,int e,ad::Boundary z){
                if(boundary.at(k).at(e).filled||!z.filled)throw ad::Unavailable{};
                boundary[k][e]=z;
            };
            for(std::size_t k=0;k<np;++k){
                const auto v=static_cast<std::size_t>(i.vesselIds[k]);
                const int e=i.ports[k].end==End::outlet?1:0;
                auto z=ad::pressure_boundary(*vessels[v],shadow[v],e,{pressure[k],pressureDirection[k]});
                const auto& p=result.ports[k].fluxState;
                if(!ad::close(z.area.v,p.area,1e-15)||!ad::close(z.outflow.v,p.outflow,1e-13))
                    throw ad::Unavailable{};
                // Freeze the native primal root exactly, retain its
                // consistent directional characteristic derivative.
                z.area.v=p.area;z.outflow.v=p.outflow;set(v,e,z);
            }
            for(const auto& receipt:result.lastJunctionTangents)
                propagateJunction(vessels,shadow,receipt,set);
            FixedFieldStep out;
            out.state.resize(2*cells);out.stateDirection.resize(2*cells);
            for(std::size_t k=0;k<nv;++k){
                const auto& v=*vessels[k];auto& s=shadow[k];
                ad::finish(v,s,{dt,0.},boundary[k]);
                const auto& actual=*native.plan->view()[k];
                for(int j=0;j<v.M;++j){
                    const auto id=offsets[k]+j;
                    if(!(s.area[j].v>0.)||!ad::close(s.area[j].v,actual.Aold[j],1e-15)||
                       !ad::close(s.flow[j].v,actual.Qold[j],1e-13))throw ad::Unavailable{};
                    out.state[id]=actual.Aold[j];out.state[cells+id]=actual.Qold[j];
                    out.stateDirection[id]=s.area[j].d;out.stateDirection[cells+id]=s.flow[j].d;
                }
            }
            for(std::size_t k=0;k<np;++k){
                const auto v=static_cast<std::size_t>(i.vesselIds[k]);
                const int e=i.ports[k].end==End::outlet?1:0;
                const auto q=shadow[v].out[e];
                if(!ad::close(q.v,result.ports[k].fluxState.outflow,1e-13))throw ad::Unavailable{};
                out.outwardVolume.push_back(result.ports[k].outwardVolume);
                out.outwardVolumeDirection.push_back(dt*q.d);
            }
            finiteVector(out.state,2*cells);finiteVector(out.stateDirection,2*cells);
            finiteVector(out.outwardVolume,np);finiteVector(out.outwardVolumeDirection,np);
            return out;
        }catch(const ad::Unavailable&){
            throw std::runtime_error("Fixed network FV map left supported native junction/linearization branch");
        }
    }
    const auto& v=*vessels.front();
    const auto n=static_cast<std::size_t>(v.M);
    finiteVector(previous,2*n);finiteVector(previousDirection,2*n);
    finiteVector(pressure,2);finiteVector(pressureDirection,2);
    namespace ad=arterial_tangent;
    try{
        std::vector<ad::Dual> a(n),q(n);double speed=0.;
        for(std::size_t k=0;k<n;++k){
            if(!(previous[k]>0.))throw ad::Unavailable{};
            a[k]={previous[k],previousDirection[k]};q[k]={previous[n+k],previousDirection[n+k]};
            const auto c=v.getWaveSpeed(a[k].v,v.A0[k],v.beta[k],v.rho);
            const double wave=std::abs(q[k].v/a[k].v)+c;
            if(!std::isfinite(wave)||!(wave>0.))throw ad::Unavailable{};
            speed=std::max(speed,wave);
        }
        if(dt>fraction*i.clock.CFL*(v.dx/speed))throw ad::Unavailable{};
        // Frozen branch derivative on limiter ties; exact existing shadow
        // remains strict on other unsupported switching branches.
        auto s=ad::predict_fields(v,a,q,{dt,0.},true);
        std::array<ad::Boundary,2> boundary;
        for(int k=0;k<2;++k){
            const int f=k?v.M:0,c=k?v.M-1:0;
            const auto ai=k?s.ar[c]:s.al[c],qi=k?s.qr[c]:s.ql[c];
            if(!(ai.v>0.))throw ad::Unavailable{};
            const double ci=v.getWaveSpeed(ai.v,v.A0Interface[f],v.betaInterface[f],v.rho);
            if(!(ci>0.)||std::abs(qi.v/ai.v)>=ci)throw ad::Unavailable{};
            auto b=ad::pressure_boundary(v,s,k,{pressure[k],pressureDirection[k]});
            const double cb=v.getWaveSpeed(b.area.v,v.A0Interface[f],v.betaInterface[f],v.rho);
            const double ub=std::abs(b.outflow.v/b.area.v);
            if(!(cb>0.)||ub>=cb||dt>i.clock.CFL*v.dx/(ub+cb))throw ad::Unavailable{};
            boundary[k]=b;
        }
        ad::finish(v,s,{dt,0.},boundary);
        FixedFieldStep out;
        for(const auto* f:{&s.area,&s.flow})for(const auto& z:*f){
            if(!std::isfinite(z.v)||!std::isfinite(z.d))throw ad::Unavailable{};
            out.state.push_back(z.v);out.stateDirection.push_back(z.d);
        }
        for(const auto& z:s.area)if(!(z.v>0.))throw ad::Unavailable{};
        for(const auto& z:s.out){out.outwardVolume.push_back(dt*z.v);out.outwardVolumeDirection.push_back(dt*z.d);}
        finiteVector(out.outwardVolume,2);finiteVector(out.outwardVolumeDirection,2);return out;
    }catch(const ad::Unavailable&){throw std::runtime_error("Fixed-field FV map left supported CFL/material/linearization branch");}
}
StepResult CoupledNetwork::acceptFixedFieldStep(double dt,const Vector& state,const Vector& pressure,double fraction){
    if(hasTrial()||!supportsFixedFields()||!std::isfinite(fraction)||fraction<=0.||fraction>1.||
       !std::isfinite(dt)||dt<=0.||dt>fraction*maxDt())
        throw std::invalid_argument("Invalid fixed-field acceptance interval");
    auto& i=*impl;const auto& vessels=i.plan->view();
    std::vector<std::size_t> offsets{0};
    for(const auto* v:vessels)offsets.push_back(offsets.back()+v->M);
    const auto cells=offsets.back();
    finiteVector(state,2*cells);finiteVector(pressure,i.ports.size());
    std::vector<PortCommand> commands;
    for(std::size_t k=0;k<i.ports.size();++k)
        commands.push_back({i.ports[k].node,Control::pressure,pressure[k]});
    try{
        auto r=trialStep(dt,commands);
        for(std::size_t k=0;k<vessels.size();++k){
            const auto& v=*vessels[k];
            for(int j=0;j<v.M;++j){
                const auto id=offsets[k]+j;
                if(!(state[id]>0.)||!arterial_tangent::close(v.Aold[j],state[id],1e-15)||
                   !arterial_tangent::close(v.Qold[j],state[cells+id],1e-13))
                    throw std::runtime_error("Solved fixed-field state differs from native FV update");
            }
        }
        // Commit the globally solved cells, preserving native reconstruction
        // and previousArea derived by the independent explicit audit.
        for(std::size_t k=0;k<vessels.size();++k){
            auto& v=*vessels[k];installFixedCells(v,state,offsets[k],cells);
            if(v.trackC0D){v.updateC0D();v.C0D=std::min(i.trial->saved[k].c0d,v.C0D);}
        }
        i.plan->validateState(i.trial->next);
        r.volumeAfter=i.currentVolume();r.volumeResidual=r.volumeAfter-r.volumeBefore+r.outwardVolume;
        if(!std::isfinite(r.volumeResidual)||std::abs(r.volumeResidual)>1e-16+1e-10*std::max(r.volumeAfter,r.volumeBefore))
            throw std::runtime_error("Solved FV storage conservation failed");
        i.trial->volume=r.volumeAfter;i.trial->maxDt=i.limit();commit();return r;
    }catch(...){rollback();throw;}
}
StepResult CoupledNetwork::trialStep(double dt, std::span<const PortCommand> commands) {
    return trialImpl(dt,commands,false,1.,1);
}
StepResult CoupledNetwork::trialWindow(double dt, std::span<const PortCommand> commands,
                                       double cflFraction, std::size_t maxSubsteps) {
    return trialImpl(dt,commands,true,cflFraction,maxSubsteps);
}
StepResult CoupledNetwork::trialPressureWaveform(double dt,const PressureWaveform& pressure,
    std::size_t substeps,double cflFraction) {
    rollback(); pressure.validate(ports().size());
    if(substeps<2||substeps>10000)throw std::invalid_argument("invalid 1D waveform substep count");
    std::vector<PortCommand> commands;commands.reserve(ports().size());
    for(std::size_t k=0;k<ports().size();++k)commands.push_back({ports()[k].node,Control::pressure,pressure.center[k]});
    return trialImpl(dt,commands,true,cflFraction,substeps,false,nullptr,false,&pressure);
}
StepResult CoupledNetwork::trialWindowLinearized(double dt,std::span<const PortCommand> commands,
    double cflFraction,std::size_t maxSubsteps){
    return trialImpl(dt,commands,true,cflFraction,maxSubsteps,true);
}
StepResult CoupledNetwork::trialRampLinearized(double dt,std::span<const PortCommand> endpoint,
    const Vector& startPressure,double cflFraction,std::size_t maxSubsteps){
    return trialImpl(dt,endpoint,true,cflFraction,maxSubsteps,true,&startPressure);
}
StepResult CoupledNetwork::trialImpl(double dt, std::span<const PortCommand> commands,
    bool subcycle,double cflFraction,std::size_t maxSubsteps,bool linearize,const Vector* startPressure,bool recordJunctions,const PressureWaveform* waveform) {
    rollback(); // all trials start from the same accepted state
    auto& i=*impl;
    const double target=time()+dt;
    if (!std::isfinite(dt) || dt<=0 || (!subcycle && dt>i.acceptedDt) ||
        !std::isfinite(target) || target<=time() || !std::isfinite(cflFraction) ||
        cflFraction<=0 || cflFraction>1 || !maxSubsteps)
        throw std::invalid_argument("invalid trial time or CFL violation");
    if (commands.size()!=i.ports.size()) throw std::invalid_argument("one command per port required");
    std::vector<const PortCommand*> ordered(i.ports.size(),nullptr);
    for (const auto& command : commands) {
        const auto pos=std::find_if(i.ports.begin(),i.ports.end(),[&](const PortInfo& p){return p.node==command.node;});
        if (pos==i.ports.end() || ordered[pos-i.ports.begin()] || !std::isfinite(command.value))
            throw std::invalid_argument("unknown, duplicate or nonfinite port command");
        if(command.control==Control::impedance && (subcycle || !std::isfinite(command.impedance) || command.impedance<0.))
            throw std::invalid_argument("impedance requires a single CFL step and nonnegative finite coefficient");
        ordered[pos-i.ports.begin()]=&command;
    }
    if ((linearize || recordJunctions) && (!supportsFixedFields() || waveform))
        throw std::invalid_argument("Window tangent unavailable for this network or waveform");
    const bool ramp=startPressure!=nullptr;
    if(ramp){
        if(!subcycle||startPressure->size()!=i.ports.size())
            throw std::invalid_argument("invalid native ramp pressure shape");
        for(std::size_t k=0;k<ordered.size();++k)
            if(ordered[k]->control!=Control::pressure||!std::isfinite((*startPressure)[k]))
                throw std::invalid_argument("native ramp requires finite pressure commands");
    }
    const double duration=target-time();
    const double stepFraction=ramp?.9*cflFraction:cflFraction;
    Impl::Trial saved;
    saved.next=i.clock;
    saved.saved.reserve(i.plan->view().size());
    for (auto* v : i.plan->view()) saved.saved.emplace_back(*v);
    saved.history=JunctionHistory::capture(i.nodes);
    i.trial.emplace(std::move(saved));
    try {
        StepResult result{time(),target,volume(),0,0,0,{}};
        result.ports.resize(i.ports.size());
        result.valves.resize(i.valves.size());
        result.stenoses.resize(i.stenoses.size());
        auto* monitor=i.cuff->monitored()?&result.cuffWindow:nullptr;
        if (monitor) i.cuff->beginWindow(*monitor);
        i.plan->beginDeviceWindow();
        double limit=i.acceptedDt;
        namespace ad=arterial_tangent;
        const auto& vessels=i.plan->view();
        const auto nv=vessels.size(),np=i.ports.size();
        bool tangent=linearize&&np>0&&np<=64&&
            std::all_of(ordered.begin(),ordered.end(),[](const auto* p){return p->control==Control::pressure;});
#if defined(HREATS_HLL_ALGEBRA) || defined(USE_TRANSPORT)
        tangent=false; // this shadow corresponds to the pinned strict non-transport HLL path
#endif
        // All supported vessel materials use the same native root receipt;
        // venous junctions include the actual discrete characteristic slope.
        std::size_t cells=0;
        for(const auto* v:vessels){
            if(v->M<=0||static_cast<std::size_t>(v->M)>1000000-cells){tangent=false;break;}
            cells+=static_cast<std::size_t>(v->M);
        }
        if(cells>1000000/std::max<std::size_t>(1,np))tangent=false;
        std::vector<std::vector<ad::Direction>> directions;
        Vector dtime(np),dlimit(np);
        if(tangent){
            directions.resize(np,std::vector<ad::Direction>(nv));
            for(auto& column:directions)for(std::size_t k=0;k<nv;++k){
                auto& d=column[k];d.area.resize(vessels[k]->M);d.flow.resize(vessels[k]->M);
                if(vessels[k]->visco)d.previous_area.resize(vessels[k]->M);
            }
            result.outwardVolumeJacobian.assign(np,Vector(np));
            result.outwardWorkJacobian.assign(np,Vector(np));
        }
        auto abandon=[&]{tangent=false;result.outwardVolumeJacobian.clear();result.outwardWorkJacobian.clear();};
        while (i.trial->next.tstart<target) {
            auto& next=i.trial->next;
            if (result.substeps>=maxSubsteps || next.step==std::numeric_limits<std::uint64_t>::max())
                throw std::runtime_error("substep limit reached");
            const double remaining=target-next.tstart;
            const double proposed=subcycle?std::min(remaining,stepFraction*limit):dt;
            const bool finalStep=!subcycle||proposed>=remaining;
            double end=finalStep?target:next.tstart+proposed;
            // Match the adapter's actual representable subwindow duration.
            double h=ramp?end-next.tstart:proposed;
            double coordinate=0.;
            if(waveform) {
                end=windowEndpoint(time(),dt,result.substeps+1,maxSubsteps);
                h=end-next.tstart;
                coordinate=midpointCoordinate(result.substeps,maxSubsteps);
                const double eps=4*std::numeric_limits<double>::epsilon()*std::max(std::abs(end),std::abs(next.tstart));
                if(h>cflFraction*limit+eps)throw std::runtime_error("shared waveform grid violates 1D CFL limit");
            }
            if (!std::isfinite(h) || h<=0 || end<=next.tstart || end>target ||
                (ramp&&h>cflFraction*limit))
                throw std::runtime_error("substep time failed to advance");
            if (i.shockMethod) {
                // A trial uses the same constant/midpoint port commands as the
                // original adapter. Integrate the two stage fluxes separately.
                for (int attempt = 0;; ++attempt) {
                    auto pending = result.ports;
                    auto stats = result.junctions;
                    auto stages = [&](int, double tau, double weight) {
                        i.junctions->advance(weight, stats, end - h + tau * h, nullptr,
                                             i.shockMethod->lossy ? shockfv::lossySplit :
                                             i.shockMethod->causalSplit ? shockfv::causalSplit : nullptr,
                                             nullptr, nullptr, i.shockMethod->networkEntropy || i.shockMethod->cellEntropy || i.shockMethod->lossy);
                        for (std::size_t k = 0; k < i.ports.size(); ++k) {
                            const auto &port = i.ports[k];
                            auto command = *ordered[k];
                            if (waveform)
                                command.value = waveform->at(k, coordinate);
                            auto sample = resolve(*i.plan->view()[i.vesselIds[k]], port.end, command);
                            auto &ledger = pending[k];
                            ledger.node = port.node;
                            ledger.fluxState = sample;
                            ledger.outwardVolume += weight * sample.outflow;
                            ledger.meanPressure += weight * sample.pressure;
                            ledger.outwardPressureWork += weight * sample.pressure * sample.outflow;
                            if (waveform)
                                ledger.outwardMoment += coordinate * weight * sample.outflow;
                        }
                    };
                    try {
                        shockfv::advance(i.plan->view(), *i.shockMethod, h, stages);
                        result.ports.swap(pending);
                        result.junctions = stats;
                        break;
                    } catch (const shockfv::Retry &e) {
                        if (!subcycle || waveform || attempt >= 16)
                            throw;
                        h = .97 * std::min(h, e.limit);
                    } catch (const std::domain_error &) {
                        if (!subcycle || waveform || attempt >= 16)
                            throw;
                        h *= .5;
                    }
                    end = next.tstart + h;
                    if (!(end > next.tstart))
                        throw std::runtime_error("unrepresentable shock retry");
                }
                next.dt = h;
                next.tstart = end;
                ++next.step;
                limit = i.limit();
                ++result.substeps;
                continue;
            }
            const double alpha=ramp?((next.tstart-result.startTime)+.5*h)/duration:1.;
            std::vector<PortCommand> stage;
            stage.reserve(ordered.size());
            for(std::size_t k=0;k<ordered.size();++k){
                auto c=*ordered[k];
                if(waveform)c.value=waveform->at(k,coordinate);
                if(ramp)c.value=std::lerp((*startPressure)[k],c.value,alpha);
                if(!std::isfinite(c.value))throw std::runtime_error("nonfinite ramp pressure");
                stage.push_back(c);
            }
            std::vector<std::vector<ad::Step>> shadow;Vector dh(np);
            std::vector<std::vector<ad::Dual>> pressureDirections;
            if(tangent)try{
                shadow.resize(np);pressureDirections.resize(np,std::vector<ad::Dual>(np));
                for(std::size_t j=0;j<np;++j){
                    if(remaining==stepFraction*limit&&-dtime[j]!=stepFraction*dlimit[j])throw ad::Unavailable{};
                    dh[j]=finalStep?-dtime[j]:stepFraction*dlimit[j];
                    const double da=ramp?(dtime[j]+.5*dh[j])/duration:0.;
                    auto& pressures=pressureDirections[j];
                    for(std::size_t k=0;k<np;++k){
                        const double dp=(k==j?alpha:0.)+
                            (ramp?da*(ordered[k]->value-(*startPressure)[k]):0.);
                        pressures[k]=ad::checked({stage[k].value,dp});
                    }
                    shadow[j].reserve(nv);
                    for(std::size_t k=0;k<nv;++k)
                        shadow[j].push_back(ad::predict(*vessels[k],directions[j][k],{h,dh[j]}));
                }
            }catch(const ad::Unavailable&){abandon();}
            next.dt=h; next.tstart=end; ++next.step;
            if (i.cuff->enabled()) i.cuff->apply(end-.5*h);
            auto boundaries=[&] {
                // The CUDA predictor checks every cell before releasing endpoints.
                if (!i.plan->accelerator()) for (auto* v : i.plan->view()) {
                    for (int j=0;j<v->M;++j) {
                        if (!std::isfinite(v->cellAl_hat[j]) || v->cellAl_hat[j]<=0 ||
                            !std::isfinite(v->cellAr_hat[j]) || v->cellAr_hat[j]<=0 ||
                            !std::isfinite(v->cellQl_hat[j]) || !std::isfinite(v->cellQr_hat[j]))
                            throw std::runtime_error(v->name+": invalid reconstructed state");
                    }
                }
                solveNodesInTeam(i.plan->data(),i.nodes,next,{},true,i.legacyActive);
                i.junctions->advance(h,result.junctions,end-.5*h,monitor);
                if(i.conservativeJunctions)refineInternalNodes(*i.plan,i.nodes);
                auditInternalNodes(*i.plan,i.nodes,h,i.clock.CFL,(linearize||recordJunctions)?&result:nullptr);
                for(std::size_t k=0;k<i.stenoses.size();++k) {
                    const auto id=i.stenoses[k];auto& n=i.nodes[id];
                    auto& up=*i.plan->view().at(n.fatherArteries.front());
                    auto& down=*i.plan->view().at(n.daughterArteries.front());
                    const auto sample=solveStenosisCharacteristic(
                        {n.coef1,n.coef2,n.coef3},up.rho,n.Qold,h,
                        [&](double q){return samplePort(up,End::outlet,{id+1,Control::outflow,q});},
                        [&](double q){return samplePort(down,End::inlet,{id+1,Control::outflow,q});});
                    auditStenosis(up,down,n,sample,h,i.clock.CFL);
                    // Only the qualified root is published; the enclosing Trial
                    // snapshot restores every face and Qold on any later failure.
                    up.AMStar=sample.upstream.area;up.QMStar=sample.flow;
                    down.A0Star=sample.downstream.area;down.Q0Star=sample.flow;
                    n.Qold=sample.flow;
                    auto& r=result.stenoses[k];r.node=id+1;r.last=sample;
                    r.signedVolume+=h*sample.flow;
                    r.dissipatedWork+=sample.dissipatedWork;
                    r.storageChange+=sample.storageChange;
                    r.backwardEulerDefect+=sample.backwardEulerDefect;
                    r.headWork+=h*sample.flow*sample.headDrop;
                    for(double x:{r.signedVolume,r.dissipatedWork,r.storageChange,r.backwardEulerDefect,r.headWork})
                        if(!std::isfinite(x))throw std::runtime_error("nonfinite stenosis window integral");
                }
                for(std::size_t k=0;k<i.valves.size();++k) {
                    const auto& valve=i.valves[k];
                    auto& a=*i.plan->view()[valve.upstream];auto& b=*i.plan->view()[valve.downstream];
                    const auto sample=solveVenousValve(valve.law,a.rho,
                        [&](double q){return resolve(a,End::outlet,{valve.node,Control::outflow,q});},
                        [&](double q){return resolve(b,End::inlet,{valve.node,Control::outflow,q});});
                    // Explicitly publish the accepted pair of numerical flux states.
                    a.AMStar=sample.upstream.area;a.QMStar=sample.flow;
                    b.A0Star=sample.downstream.area;b.Q0Star=sample.flow;
                    const double limitA=i.clock.CFL*a.dx/(sample.flow/sample.upstream.area+sample.upstream.waveSpeed);
                    const double limitB=i.clock.CFL*b.dx/(sample.flow/sample.downstream.area+sample.downstream.waveSpeed);
                    if(!std::isfinite(limitA)||!std::isfinite(limitB)||h>std::min(limitA,limitB))
                        throw std::runtime_error("venous valve face CFL violation");
                    auto& ledger=result.valves[k];ledger.node=valve.node;ledger.last=sample;
                    ledger.forwardVolume+=h*sample.flow;ledger.dissipatedHeadWork+=h*sample.lossPower;
                    if(sample.open)ledger.openDuration+=h;
                    if(!std::isfinite(ledger.forwardVolume)||!std::isfinite(ledger.dissipatedHeadWork)||!std::isfinite(ledger.openDuration))
                        throw std::runtime_error("nonfinite valve integral");
                }
                for (std::size_t k=0;k<i.ports.size();++k) {
                    const auto& port=i.ports[k];
                    const auto sample=resolve(*i.plan->view()[i.vesselIds[k]],port.end,stage[k]);
                    if(ramp&&std::abs(sample.pressure-stage[k].value)>1e-6+1e-8*std::abs(stage[k].value))
                        throw std::runtime_error("native ramp static pressure mismatch");
                    const auto& v=*i.plan->view()[i.vesselIds[k]];
                    const double faceLimit=i.clock.CFL*v.dx/(std::abs(sample.outflow/sample.area)+sample.waveSpeed);
                    if (!std::isfinite(faceLimit) || h>faceLimit)
                        throw std::runtime_error("external face CFL violation; retry with a smaller dt/fraction");
                    auto& r=result.ports[k]; r.node=port.node; r.fluxState=sample;
                    r.outwardVolume+=h*sample.outflow; r.meanPressure+=h*sample.pressure;
                    r.outwardPressureWork+=h*sample.pressure*sample.outflow;
                    if(waveform) r.outwardMoment+=coordinate*h*sample.outflow;
                }
                // At this point every real boundary/junction root is known,
                // while the accepted substep cell fields have not been advanced.
                if(tangent)try{
                    if(!result.lastJunctionTangentsComplete)throw ad::Unavailable{};
                    for(std::size_t j=0;j<np;++j){
                        std::vector<std::array<ad::Boundary,2>> boundary(nv);
                        auto set=[&](std::size_t k,int e,ad::Boundary z){
                            if(boundary.at(k).at(e).filled||!z.filled)throw ad::Unavailable{};
                            boundary[k][e]=z;
                        };
                        for(std::size_t k=0;k<np;++k){
                            const auto v=static_cast<std::size_t>(i.vesselIds[k]);
                            const int e=i.ports[k].end==End::outlet?1:0;
                            const auto z=ad::pressure_boundary(*vessels[v],shadow[j][v],e,pressureDirections[j][k]);
                            const auto& native=result.ports[k].fluxState;
                            if(!ad::close(z.area.v,native.area,1e-15)||!ad::close(z.outflow.v,native.outflow,1e-13))
                                throw ad::Unavailable{};
                            set(v,e,z);
                        }
                        for(const auto& receipt:result.lastJunctionTangents)
                            propagateJunction(vessels,shadow[j],receipt,set);
                        for(std::size_t v=0;v<nv;++v)
                            ad::finish(*vessels[v],shadow[j][v],{h,dh[j]},boundary[v]);
                    }
                }catch(const ad::Unavailable&){abandon();}
            };
            if (i.parallel) i.plan->advanceOneStepChecked(h,boundaries);
            else i.plan->advanceOneStepSerial(h,boundaries);
            i.plan->validateState(next);
            if (i.cuff->enabled()) {
                result.cuffPressureMmHg=i.cuff->apply(end);
                result.cuffDisplacementMl=i.cuff->displacement();
                if (monitor) i.cuff->sampleWindow(*monitor,end,h);
            }
            limit=i.limit(); ++result.substeps;
            if(tangent)try{
                for(std::size_t j=0;j<np;++j){
                    for(std::size_t v=0;v<nv;++v)ad::accept(*vessels[v],shadow[j][v],directions[j][v]);
                    for(std::size_t k=0;k<np;++k){
                        const auto v=static_cast<std::size_t>(i.vesselIds[k]);
                        const auto e=i.ports[k].end==End::outlet?1:0;
                        const auto q=result.ports[k].fluxState.outflow;
                        const auto out=shadow[j][v].out[e];
                        if(!ad::close(q,out.v,1e-13))throw ad::Unavailable{};
                        auto& value=result.outwardVolumeJacobian[k][j];
                        value+=dh[j]*q+h*out.d;
                        const auto pressure=pressureDirections[j][k];
                        const double nativePressure=result.ports[k].fluxState.pressure;
                        auto& work=result.outwardWorkJacobian[k][j];
                        work+=dh[j]*nativePressure*q+h*(pressure.d*q+nativePressure*out.d);
                        if(!std::isfinite(value)||!std::isfinite(work))throw ad::Unavailable{};
                    }
                    dtime[j]=finalStep?0.:dtime[j]+dh[j];
                    if(end<target){
                        double minimum=std::numeric_limits<double>::infinity();
                        for(const auto* v:vessels)minimum=std::min(minimum,v->dx/v->maxCharacteristicSpeed);
                        bool found=false;double slope=0.;
                        for(std::size_t v=0;v<nv;++v)if(vessels[v]->dx/vessels[v]->maxCharacteristicSpeed==minimum){
                            const double d=ad::limit_direction(*vessels[v],directions[j][v],limit);
                            if(found&&d!=slope)throw ad::Unavailable{};
                            slope=d;found=true;
                        }
                        if(!found)throw ad::Unavailable{};
                        dlimit[j]=slope;
                    }
                }
            }catch(const ad::Unavailable&){abandon();}
        }
        if(tangent){
            result.sensitivityCellOffsets.push_back(0);result.sensitivityPreviousAreaOffsets.push_back(0);
            for(const auto* v:vessels){
                result.sensitivityVessels.push_back(v->name);
                result.sensitivityCellOffsets.push_back(result.sensitivityCellOffsets.back()+v->M);
                result.sensitivityPreviousAreaOffsets.push_back(result.sensitivityPreviousAreaOffsets.back()+(v->visco?v->M:0));
            }
            for(auto& column:directions){
                Vector area,flow,previous;
                for(auto& d:column){
                    area.insert(area.end(),d.area.begin(),d.area.end());
                    flow.insert(flow.end(),d.flow.begin(),d.flow.end());
                    previous.insert(previous.end(),d.previous_area.begin(),d.previous_area.end());
                }
                result.areaSensitivity.push_back(std::move(area));
                result.flowSensitivity.push_back(std::move(flow));
                if(!previous.empty())result.previousAreaSensitivity.push_back(std::move(previous));
            }
        }
        for (auto& r:result.ports) {
            result.outwardVolume+=r.outwardVolume; r.meanPressure/=ramp?duration:dt;
            if (!std::isfinite(r.outwardVolume) || !std::isfinite(r.meanPressure) || !std::isfinite(r.outwardPressureWork) || !std::isfinite(r.outwardMoment))
                throw std::runtime_error("invalid integrated port response");
        }
        if(waveform && result.substeps!=maxSubsteps)throw std::runtime_error("incomplete waveform grid");
        i.plan->endDeviceWindow();
        result.volumeAfter=i.currentVolume();
        result.volumeResidual=result.volumeAfter-result.volumeBefore+result.outwardVolume;
        if (!std::isfinite(result.volumeResidual)) throw std::runtime_error("invalid volume balance");
        i.trial->volume=result.volumeAfter; i.trial->maxDt=limit;
        return result;
    } catch (...) { i.plan->discardDeviceWindow(); rollback(); throw; }
}
CellResidualLayout CoupledNetwork::cellResidualLayout() const {
    std::vector<CellResidualBlock> blocks;
    blocks.reserve(impl->plan->view().size());
    for(const auto* v:impl->plan->view())
        blocks.push_back({v->name,static_cast<std::size_t>(v->M),v->dx});
    return CellResidualLayout(std::move(blocks));
}
std::vector<double> CoupledNetwork::committedCellState() const {
    if(hasTrial())throw std::logic_error("cell state requires accepted network");
    const auto layout=cellResidualLayout();
    std::vector<double> state(layout.size());
    for(std::size_t k=0;k<layout.blocks().size();++k) {
        const auto& b=layout.blocks()[k];const auto& v=*impl->plan->view()[k];
        std::copy(v.Aold.begin(),v.Aold.end(),state.begin()+b.areaOffset);
        std::copy(v.Qold.begin(),v.Qold.end(),state.begin()+b.flowOffset);
    }
    layout.validateState(state);
    return state;
}
bool CoupledNetwork::supportsCellResidual() const {
    if (impl->shockMethod || impl->plan->accelerator()) return false;
    if (impl->junctions->enabled() || impl->cuff->enabled()) return false;
#if defined(USE_TRANSPORT) || defined(USE_ADIOS2)
    return false;
#else
    if(!impl->valves.empty())return false;
    for(const auto* v:impl->plan->view())if(v->visco)return false;
    for(const auto& n:impl->nodes) {
        if(n.boundaryType==NodeBase::COUPLED)continue;
        if(n.boundaryType!=NodeBase::NONE&&n.boundaryType!=NodeBase::JUNCTIONRESISTANCE)return false;
        // Require the existing conservative refinement on interior junctions.
        if(!impl->conservativeJunctions)return false;
    }
    return true;
#endif
}
namespace {
std::size_t residualMaxCells(const CellResidualLayout& layout) {
    std::size_t n=0;
    for(const auto& b:layout.blocks())n=std::max(n,b.cells);
    return n;
}
}
struct CellResidualEvaluator::Impl {
    // Lifetime order: the native network owns all of its vessel spans.
    std::unique_ptr<CoupledNetwork> scratch;
    CellResidualLayout layout;
    Workspace work;
    std::vector<std::size_t> ordered;
    std::vector<double> outward;
    CellSpatialRhs pending, observation;
    DirectionalBaseCache<PortCommand,CellSpatialRhs> directionalBase;
    struct VesselDirection {
        std::vector<FaceDirection> cells;
        std::vector<FaceMaterial> material,faces;
        std::vector<ReconstructedCellDirection> rec;
        std::vector<FluxDirection> flux;
        bool left=false,right=false;
    };
    std::vector<VesselDirection> directions;
    std::vector<double> outwardDirection;
    explicit Impl(const CoupledNetwork& source):
        scratch(source.cloneCommitted()),layout(scratch->cellResidualLayout()),
        work(residualMaxCells(layout)),ordered(scratch->ports().size()),
        outward(scratch->ports().size()),directions(layout.blocks().size()),
        outwardDirection(scratch->ports().size()) {
        pending.rhs.resize(layout.size());
        pending.ports.resize(ordered.size());
    }
};
CellResidualEvaluator::CellResidualEvaluator(const CoupledNetwork& source) {
    if(source.hasTrial())throw std::logic_error("residual workspace requires accepted network");
    if(!source.supportsCellResidual())throw std::invalid_argument("unsupported cell residual network");
    impl=std::make_unique<Impl>(source);
}
CellResidualEvaluator::~CellResidualEvaluator()=default;
const CellResidualLayout& CellResidualEvaluator::layout() const noexcept{return impl->layout;}
const std::vector<PortInfo>& CellResidualEvaluator::ports() const noexcept{return impl->scratch->ports();}
std::unique_ptr<CellResidualEvaluator> CoupledNetwork::makeCellResidualEvaluator() const {
    return std::unique_ptr<CellResidualEvaluator>(new CellResidualEvaluator(*this));
}
CellSpatialRhs CoupledNetwork::evaluateCellRhs(std::span<const double> state,
    std::span<const PortCommand> commands) const {
    return makeCellResidualEvaluator()->evaluate(state,commands);
}
CellSpatialRhs CellResidualEvaluator::evaluate(std::span<const double> state,
    std::span<const PortCommand> commands) {
    CellSpatialRhs output;
    evaluateInto(state,commands,output);
    return output;
}
std::vector<VesselEnds> CellResidualEvaluator::sampleVesselEnds(std::span<const double> state,
    std::span<const PortCommand> commands) {
    // Evaluate on scratch so we never reinterpret a saved Hancock midpoint
    // flux as an instantaneous observation at the end of a time step.
    evaluateInto(state, commands, impl->observation);
    const auto& vessels = impl->scratch->impl->plan->view();
    std::vector<VesselEnds> ends;
    ends.reserve(vessels.size());
    for (const auto* v : vessels) {
        const auto sample = [&](int face, double a, double q) {
            const double p = v->getPressure(a, v->A0Interface[face], v->betaInterface[face],
                                             v->Pext[face == 0 ? 0 : v->M-1], v->Pdiastole);
            if (!std::isfinite(p)) throw std::runtime_error("nonfinite vessel end pressure");
            return VesselEndState{a,q,p};
        };
        ends.push_back({v->name, sample(0,v->A0Star,v->Q0Star), sample(v->M,v->AMStar,v->QMStar)});
    }
    return ends;
}
void CellResidualEvaluator::evaluateInto(std::span<const double> state,
    std::span<const PortCommand> commands,CellSpatialRhs& output) {
    // Even an invalid or failing public primal call must not leave a
    // directional cache key attached to possibly overwritten scratch.
    impl->directionalBase.invalidate();
    const auto& layout=impl->layout;layout.validateState(state);
    if(commands.size()!=ports().size())throw std::invalid_argument("one residual command per port required");
    auto& ordered=impl->ordered;
    const auto missing=commands.size();
    std::fill(ordered.begin(),ordered.end(),missing);
    for(std::size_t j=0;j<commands.size();++j) {
        const auto& command=commands[j];
        const auto pos=std::find_if(ports().begin(),ports().end(),
            [&](const PortInfo& p){return p.node==command.node;});
        if(pos==ports().end()||ordered[pos-ports().begin()]!=missing||!std::isfinite(command.value)||
           (command.control!=Control::pressure&&command.control!=Control::outflow&&
            command.control!=Control::absorbing&&command.control!=Control::impedance)||
           (command.control==Control::impedance&&(!std::isfinite(command.impedance)||command.impedance<0.)))
            throw std::invalid_argument("invalid residual port command");
        ordered[pos-ports().begin()]=j;
    }
    auto& i=*impl->scratch->impl;
    auto& work=impl->work;
    auto checkFace=[](const Artery& v,double a,double q,int face){
        if(!std::isfinite(a)||a<=0.||!std::isfinite(q))
            throw std::runtime_error("invalid residual reconstructed face");
        const double c=v.getWaveSpeed(a,v.A0Interface[face],v.betaInterface[face],v.rho);
        if(!std::isfinite(c)||c<=0.||!(std::abs(q/a)<c))
            throw std::runtime_error("residual requires subcritical reconstructed faces");
    };
    for(std::size_t k=0;k<layout.blocks().size();++k) {
        const auto& b=layout.blocks()[k];auto& v=*i.plan->view()[k];
        std::copy_n(state.begin()+b.areaOffset,b.cells,v.Aold.begin());
        std::copy_n(state.begin()+b.flowOffset,b.cells,v.Qold.begin());
        for(std::size_t j=0;j<b.cells;++j) {
            const double a=v.Aold[j],q=v.Qold[j];
            const double c=v.getWaveSpeed(a,v.A0[j],v.beta[j],v.rho);
            if(!std::isfinite(c)||c<=0.||!(std::abs(q/a)<c))
                throw std::runtime_error("residual requires subcritical cell states");
        }
        // Every evaluation replaces all cell data and every face state.
        // Poison the old boundary values so a missed publication cannot
        // pass an audit by accidentally reusing a previous candidate.
        const double unset=std::numeric_limits<double>::quiet_NaN();
        v.A0Star=unset;v.AMStar=unset;v.Q0Star=unset;v.QMStar=unset;
        // dt=0 disables the Hancock time predictor, not spatial MUSCL.
        v.reconstructCellBoundaryValue(v.Qold,v.Aold,
#ifdef USE_TRANSPORT
            v.Psi,
#endif
            0.,work.reconstruction);
        for(int j=0;j<v.M;++j) {
            checkFace(v,v.cellAl_hat[j],v.cellQl_hat[j],j);
            checkFace(v,v.cellAr_hat[j],v.cellQr_hat[j],j+1);
        }
    }
    auto clock=i.clock;clock.dt=0.;
    solveNodesInTeam(i.plan->data(),i.nodes,clock,{},true);
    if(i.conservativeJunctions)refineInternalNodes(*i.plan,i.nodes);
    auditInternalNodes(*i.plan,i.nodes,0.,i.clock.CFL);
    auto& result=impl->pending;
    // This is the inactive buffer. It can contain a previous caller's
    // output after a swap; resize before writing the complete new result.
    result.rhs.resize(layout.size());result.ports.resize(ports().size());
    auto& outward=impl->outward;
    for(std::size_t k=0;k<i.ports.size();++k) {
        const auto sample=resolve(*i.plan->view()[i.vesselIds[k]],i.ports[k].end,commands[ordered[k]]);
        result.ports[k]=sample;outward[k]=sample.outflow;
    }
    for(std::size_t k=0;k<layout.blocks().size();++k) {
        const auto& b=layout.blocks()[k];auto& v=*i.plan->view()[k];
        // Verify both endpoint states were actually published this call.
        checkFace(v,v.A0Star,v.Q0Star,0);
        checkFace(v,v.AMStar,v.QMStar,v.M);
        // Same native HLL flux and spatial source assembly as solverEuler,
        // with no time predictor and no mutation of the candidate cell state.
        v.RHS(v.Qold,v.Aold,
#ifdef USE_TRANSPORT
            v.Psi,
#endif
            0.,0,work.euler);
        std::copy_n(work.euler.RHSA.begin(),b.cells,result.rhs.begin()+b.areaOffset);
        std::copy_n(work.euler.RHSQ.begin(),b.cells,result.rhs.begin()+b.flowOffset);
    }
    layout.validateVector(result.rhs);
    result.mass=spatialMassBalance(layout,result.rhs,outward);
    if(std::abs(result.mass.defect)>1e-15+1e-10*result.mass.scale)
        throw std::runtime_error("cell residual finite-volume mass balance failed");
    // Publish only after the complete finite and conservative residual.
    // No allocation or throwing operation is needed at this boundary.
    output.rhs.swap(result.rhs);
    output.ports.swap(result.ports);
    std::swap(output.mass,result.mass);
}
const CellSpatialRhs& CellResidualEvaluator::prepareDirectionalBase(std::span<const double> state,
    std::span<const PortCommand> commands){
    return impl->directionalBase.get(state,commands,
        [this](std::span<const double> s,std::span<const PortCommand> c){return evaluate(s,c);});
}
DirectionalBaseStats CellResidualEvaluator::directionalBaseStats() const noexcept{
    return impl->directionalBase.stats();
}
CellSpatialDirection CellResidualEvaluator::evaluateDirection(std::span<const double> state,
    std::span<const PortCommand> commands,std::span<const double> direction,
    std::span<const CellPortCommandDirection> commandDirections,bool selectNewtonMC) {
    const auto& layout=impl->layout;layout.validateVector(direction);
    if(commandDirections.size()!=commands.size())throw std::invalid_argument("residual command direction shape");
    for(std::size_t j=0;j<commands.size();++j){
        const auto d=commandDirections[j];
        if(!std::isfinite(d.dValue)||!std::isfinite(d.dImpedance)||
           (commands[j].control!=Control::impedance&&d.dImpedance!=0.))
            throw std::invalid_argument("invalid residual command direction");
    }
    CellSpatialDirection result;
    // Exact-key hits reuse the native reconstructed and solved base faces.
    // The public primal path invalidates the key before any scratch mutation.
    result.primal=prepareDirectionalBase(state,commands);
    auto& i=*impl->scratch->impl;
    auto& vd=impl->directions;
    const auto near=[](double actual,double expected,double scale){
        if(!std::isfinite(actual)||!std::isfinite(expected)||!std::isfinite(scale)||scale<=0.||
           std::abs(actual-expected)>2e-9*std::max({scale,std::abs(actual),std::abs(expected)}))
            throw std::runtime_error("native JVP primal mismatch");
    };
    for(std::size_t k=0;k<vd.size();++k){
        auto& d=vd[k];d.left=d.right=false;
        const auto& blk=layout.blocks()[k];auto& v=*i.plan->view()[k];
        const auto n=blk.cells;const auto kind=v.isVein()?WallKind::vein:WallKind::artery;
        d.cells.resize(n);d.material.resize(n);d.faces.resize(n+1);d.rec.resize(n);d.flux.resize(n+1);
        for(std::size_t j=0;j<n;++j){
            d.cells[j]={state[blk.areaOffset+j],state[blk.flowOffset+j],direction[blk.areaOffset+j],direction[blk.flowOffset+j]};
            d.material[j]={v.A0[j],v.beta[j],v.rho,kind};
        }
        for(std::size_t j=0;j<=n;++j)d.faces[j]={v.A0Interface[j],v.betaInterface[j],v.rho,kind};
        reconstructCellDirections(d.cells,d.material,d.faces,v.dx,
            v.cslReconstruction?ReconstructionKind::characteristic_csl:
            v.mcReconstruction?ReconstructionKind::mc:ReconstructionKind::legacy,
            v.isVein()||v.wellBalancedArtery,d.rec,selectNewtonMC);
        for(std::size_t j=0;j<n;++j){
            auto& r=d.rec[j];
            if(!r.directional&&!r.krylovLinear)throw std::runtime_error("discontinuous reconstruction branch has no qualified direction");
            result.smooth=result.smooth&&r.smooth;
            result.krylovLinear=result.krylovLinear&&r.krylovLinear;
            const auto check=[&](FaceDirection& f,double a,double q,FaceMaterial m){
                const double c=v.getWaveSpeed(a,m.a0,m.beta,m.rho);
                near(f.area,a,m.a0);near(f.flow,q,m.a0*c);
                // Use exact native primal values for downstream flux derivatives.
                f.area=a;f.flow=q;
            };
            check(r.left,v.cellAl_hat[j],v.cellQl_hat[j],d.faces[j]);
            check(r.right,v.cellAr_hat[j],v.cellQr_hat[j],d.faces[j+1]);
        }
        for(std::size_t j=1;j<n;++j){
            d.flux[j]=hllFaceDirection(d.rec[j-1].right,d.rec[j].left,d.faces[j]);
            result.smooth=result.smooth&&d.flux[j].smooth;
            result.krylovLinear=result.krylovLinear&&(d.flux[j].smooth||d.flux[j].frozenWaveSpeeds);
        }
    }
    const auto link=[&](std::size_t k,End end,double resistance){
        auto& v=*i.plan->view()[k];auto& d=vd[k];
        const bool inlet=end==End::inlet;const std::size_t f=inlet?0:v.M,j=inlet?0:v.M-1;
        const double a=inlet?v.A0Star:v.AMStar,q=axialSign(end)*(inlet?v.Q0Star:v.QMStar);
        const auto m=d.faces[f];const double c=v.getWaveSpeed(a,m.a0,m.beta,m.rho);
        const double p=v.getPressure(a,m.a0,m.beta,v.Pext[j],v.Pdiastole);
        return JunctionDirectionInput{end,inlet?d.rec[j].left:d.rec[j].right,m,
            v.Pext[j]+(v.isVein()?0.:v.Pdiastole),resistance,{a,p,q,c,-m.rho*c*c/(a*(c-q/a))}};
    };
    const auto publish=[&](std::size_t k,End end,FluxDirection f){
        auto& d=vd[k];bool& used=end==End::inlet?d.left:d.right;
        if(used)throw std::logic_error("duplicate JVP endpoint");
        used=true;d.flux[end==End::inlet?0:d.flux.size()-1]=f;
    };
    for(const auto& node:i.nodes){
        if(node.boundaryType==NodeBase::COUPLED)continue;
        if(node.boundaryType!=NodeBase::NONE&&node.boundaryType!=NodeBase::JUNCTIONRESISTANCE)
            throw std::logic_error("unsupported stateful JVP node");
        std::array<JunctionDirectionInput,4> f{};std::array<std::size_t,4> ids{};std::size_t count=0;
        auto add=[&](int id,End end){
            auto& v=*i.plan->view().at(id);
            const double r=node.boundaryType==NodeBase::JUNCTIONRESISTANCE?
                (end==End::inlet?v.R_proximal:v.R_distal):0.;
            ids.at(count)=id;f.at(count++)=link(id,end,r);
        };
        for(int id:node.fatherArteries)add(id,End::outlet);
        for(int id:node.daughterArteries)add(id,End::inlet);
        const auto tangent=linearizeJunctionSample(std::span<const JunctionDirectionInput>(f.data(),count));
        for(std::size_t j=0;j<count;++j)publish(ids[j],f[j].end,tangent.faces[j].flux);
    }
    result.ports.resize(i.ports.size());auto& outward=impl->outwardDirection;
    for(std::size_t j=0;j<i.ports.size();++j){
        const auto k=i.vesselIds[j];const auto end=i.ports[j].end;const auto f=link(k,end,0.);
        const auto index=impl->ordered[j];const auto cmd=commands[index];const auto dc=commandDirections[index];
        const auto sample=result.primal.ports[j];
        auto p=(cmd.control==Control::pressure||cmd.control==Control::outflow)?
            linearizePortSample(end,cmd.control,cmd.value,dc.dValue,f.interior,f.material,f.wallOffset,sample):
            linearizeTerminalPortSample(end,{cmd.control,cmd.value,dc.dValue,
                cmd.control==Control::impedance?cmd.impedance:0.,dc.dImpedance},
                f.interior,f.material,f.wallOffset,sample);
        publish(k,end,p.flux);outward[j]=p.dOutflow;result.ports[j]=p;
    }
    result.rhsDirection.resize(layout.size());
    for(std::size_t k=0;k<vd.size();++k){
        auto& d=vd[k];const auto& blk=layout.blocks()[k];auto& v=*i.plan->view()[k];
        if(!d.left||!d.right)throw std::logic_error("missing JVP endpoint");
        for(std::size_t j=0;j<blk.cells;++j){
            const auto l=d.flux[j],r=d.flux[j+1];
            const auto source=v.isVein()||v.wellBalancedArtery?
                balancedSourceDirection(d.rec[j].left,d.rec[j].right,d.faces[j],d.faces[j+1],v.Cf,v.dx):
                arterialSourceDirection(d.cells[j],v.rho,v.Cf,v.dbetadx[j],v.dbetaDivideSqrtA0dx[j]);
            const auto ai=blk.areaOffset+j,qi=blk.flowOffset+j;
            const double c=v.getWaveSpeed(d.cells[j].area,d.material[j].a0,d.material[j].beta,v.rho);
            near(-(r.area-l.area)/v.dx,result.primal.rhs[ai],d.cells[j].area*c/v.dx);
            near(-(r.momentum-l.momentum)/v.dx+source.value,result.primal.rhs[qi],d.cells[j].area*c*c/v.dx);
            result.rhsDirection[ai]=-(r.dArea-l.dArea)/v.dx;
            result.rhsDirection[qi]=-(r.dMomentum-l.dMomentum)/v.dx+source.derivative;
        }
    }
    layout.validateVector(result.rhsDirection);
    result.massDirection=spatialMassBalance(layout,result.rhsDirection,outward);
    if(std::abs(result.massDirection.defect)>1e-18+1e-10*result.massDirection.scale)
        throw std::runtime_error("spatial JVP mass balance failed");
    return result;
}
namespace {
// Both local column assemblers must cover the complete endpoint stencil.
template<class Append>
void endpointStencil(const Artery& v, bool inlet, std::size_t j, Append append) {
    append(j);
    if(v.cslReconstruction) {
        if(v.M>=3) {
            append(inlet?j+1:j-1);
            append(inlet?j+2:j-2);
        }
    } else if(!inlet && !v.mcReconstruction && j>0)append(j-1);
}
// Shared zero-predictor endpoint reconstruction for local pressure and
// internal-node columns. The sentinel column layout.size() gives the
// native primal with a zero interior direction.
FaceDirection localEndpointDirection(Artery& v,const CellResidualBlock& blk,End end,std::size_t column){
    using namespace reconstruction_detail;
    const bool inlet=end==End::inlet;
    const std::size_t j=inlet?0:blk.cells-1,f=inlet?0:blk.cells;
    const bool balanced=v.isVein()||v.wellBalancedArtery;
    const auto kind=v.isVein()?WallKind::vein:WallKind::artery;
    const auto limiter=v.mcReconstruction?ReconstructionKind::mc:ReconstructionKind::legacy;
    const FaceMaterial material{v.A0Interface[f],v.betaInterface[f],v.rho,kind};
    const auto cellMaterial=[&](std::size_t c){return FaceMaterial{v.A0[c],v.beta[c],v.rho,kind};};
    const auto cell=[&](std::size_t c,std::size_t column){
        return FaceDirection{v.Aold[c],v.Qold[c],column==blk.areaOffset+c?1.:0.,
            column==blk.flowOffset+c?1.:0.};
    };
    const auto current=cell(j,column);
    const Jet a=limitedValue(current,cellMaterial(j),balanced),q(current.flow,current.dFlow);
    Jet da,dq;
    if (v.cslReconstruction) {
        const Jet area(current.area,current.dArea);
        const Jet wave=spatial_detail::wall(area,cellMaterial(j)).speed;
        const Jet scale=balanced?area/(v.rho*wave*wave):Jet(1.);
        const auto g=characteristic::differentiate(j,blk.cells,v.dx,q/area,wave,scale,Jet(0.),
            [&](std::size_t k){return limitedValue(cell(k,column),cellMaterial(k),balanced);},
            [&](std::size_t k){const auto x=cell(k,column);return Jet(x.flow,x.dFlow);},false);
        if (!g.smooth)throw std::runtime_error("nonsmooth endpoint cannot define a coupling column");
        da=g.field; dq=g.flow;
    } else {
        Jet leftA,leftQ;
        if(!inlet&&j>0){
            const auto prev=cell(j-1,column);
            leftA=a-limitedValue(prev,cellMaterial(j-1),balanced);
            leftQ=q-Jet(prev.flow,prev.dFlow);
        }
        const bool first=inlet||blk.cells==1,last=!inlet||blk.cells==1;
        const auto sa=limitedSlopeDirection(scalar(leftA),{},v.dx,limiter,first,last);
        const auto sq=limitedSlopeDirection(scalar(leftQ),{},v.dx,limiter,first,last);
        if(!sa.smooth||!sa.directional||!sq.smooth||!sq.directional)
            throw std::runtime_error("nonsmooth endpoint cannot define a coupling column");
        da=jet(inlet?sa.left:sa.right); dq=jet(inlet?sq.left:sq.right);
    }
    const double sign=inlet?-.5:.5;
    auto interior=face(areaFromLimited(a+sign*v.dx*da,material,balanced),q+sign*v.dx*dq,material);
    const double actualA=inlet?v.cellAl_hat[j]:v.cellAr_hat[j];
    const double actualQ=inlet?v.cellQl_hat[j]:v.cellQr_hat[j];
    const double c=v.getWaveSpeed(actualA,material.a0,material.beta,material.rho);
    const auto near=[](double a,double b,double scale){
        return std::isfinite(a)&&std::isfinite(b)&&std::isfinite(scale)&&scale>0.&&
            std::abs(a-b)<=2e-9*std::max({scale,std::abs(a),std::abs(b)});};
    if(!near(interior.area,actualA,material.a0)||!near(interior.flow,actualQ,material.a0*c))
        throw std::runtime_error("native local endpoint primal mismatch");
    interior.area=actualA;interior.flow=actualQ;
    return interior;
}
}
std::vector<PressurePortLinearization> CellResidualEvaluator::pressurePortColumns(
    std::span<const double> state,std::span<const PortCommand> commands){
    for(const auto& c:commands)if(c.control!=Control::pressure)
        throw std::invalid_argument("local columns require pressure-controlled ports");
    const auto& primal=prepareDirectionalBase(state,commands);
    const auto& layout=impl->layout;auto& i=*impl->scratch->impl;
    std::vector<PressurePortLinearization> result;result.reserve(i.ports.size());
    for(std::size_t k=0;k<i.ports.size();++k){
        const auto vessel=i.vesselIds[k];auto& v=*i.plan->view()[vessel];
        const auto& blk=layout.blocks()[vessel];const auto end=i.ports[k].end;
        const bool inlet=end==End::inlet;
        const std::size_t j=inlet?0:blk.cells-1,f=inlet?0:blk.cells;
        const FaceMaterial material{v.A0Interface[f],v.betaInterface[f],v.rho,
            v.isVein()?WallKind::vein:WallKind::artery};
        const auto offset=v.Pext[j]+(v.isVein()?0.:v.Pdiastole);
        const auto local=[&](std::size_t column,double commandDirection){
            const auto interior=localEndpointDirection(v,blk,end,column);
            return linearizePortSample(end,Control::pressure,commands[impl->ordered[k]].value,
                commandDirection,interior,material,offset,primal.ports[k]);
        };
        const auto p=local(layout.size(),1.);
        // Left boundary flux enters the cell RHS, right boundary leaves it.
        const double rhsSign=-axialSign(end)/blk.dx;
        PressurePortLinearization row{blk.areaOffset+j,blk.flowOffset+j,
            rhsSign*p.flux.dArea,rhsSign*p.flux.dMomentum,p.dOutflow,{}};
        const auto append=[&](std::size_t c){
            for(auto col:{blk.areaOffset+c,blk.flowOffset+c}){
                const double dq=local(col,0.).dOutflow;
                if(dq!=0.)row.cells.push_back({col,dq});
            }
        };
        endpointStencil(v,inlet,j,append);
        result.push_back(std::move(row));
    }
    return result;
}
std::vector<SchurEntry> CellResidualEvaluator::junctionCrossEntries(
    std::span<const double> state,std::span<const PortCommand> commands,double dt){
    if(!std::isfinite(dt)||dt<=0.)throw std::invalid_argument("invalid junction correction timestep");
    (void)prepareDirectionalBase(state,commands);
    const auto& layout=impl->layout;auto& i=*impl->scratch->impl;
    // Combine contributions if a pair of vessels shares more than one
    // internal node. No same-vessel term is added to the baseline T.
    std::map<std::pair<std::size_t,std::size_t>,double> entries;
    const auto add=[&](std::size_t row,std::size_t col,double value){
        if(!std::isfinite(value))throw std::runtime_error("nonfinite junction correction entry");
        auto& x=entries[{row,col}];x+=value;
        if(!std::isfinite(x))throw std::runtime_error("overflowing junction correction entry");
    };
    for(const auto& node:i.nodes){
        if(node.boundaryType==NodeBase::COUPLED)continue;
        if(node.boundaryType!=NodeBase::NONE&&node.boundaryType!=NodeBase::JUNCTIONRESISTANCE)
            throw std::logic_error("unsupported junction correction node");
        std::array<JunctionDirectionInput,4> f{};std::array<std::size_t,4> ids{};
        std::size_t count=0;
        auto link=[&](int id,End end){
            const auto k=static_cast<std::size_t>(id);
            auto& v=*i.plan->view().at(k);const auto& b=layout.blocks().at(k);
            const bool inlet=end==End::inlet;
            const std::size_t j=inlet?0:b.cells-1,face=inlet?0:b.cells;
            const FaceMaterial m{v.A0Interface[face],v.betaInterface[face],v.rho,
                v.isVein()?WallKind::vein:WallKind::artery};
            const double a=inlet?v.A0Star:v.AMStar,q=axialSign(end)*(inlet?v.Q0Star:v.QMStar);
            const double c=v.getWaveSpeed(a,m.a0,m.beta,m.rho);
            const double p=v.getPressure(a,m.a0,m.beta,v.Pext[j],v.Pdiastole);
            const double r=node.boundaryType==NodeBase::JUNCTIONRESISTANCE?
                (inlet?v.R_proximal:v.R_distal):0.;
            ids.at(count)=k;f.at(count++)={end,localEndpointDirection(v,b,end,layout.size()),m,
                v.Pext[j]+(v.isVein()?0.:v.Pdiastole),r,{a,p,q,c,-m.rho*c*c/(a*(c-q/a))}};
        };
        for(int id:node.fatherArteries)link(id,End::outlet);
        for(int id:node.daughterArteries)link(id,End::inlet);
        // Each node has at most four ports. Only endpoint stencil columns
        // enter its local characteristic elimination.
        for(std::size_t source=0;source<count;++source){
            const auto id=ids[source];auto& v=*i.plan->view()[id];const auto& b=layout.blocks()[id];
            const auto end=f[source].end;const bool inlet=end==End::inlet;
            const auto j=inlet?std::size_t{0}:b.cells-1;
            const auto probe=[&](std::size_t cell){
                for(const auto col:{b.areaOffset+cell,b.flowOffset+cell}){
                    auto dirs=f;
                    dirs[source].interior=localEndpointDirection(v,b,end,col);
                    const auto tangent=linearizeJunctionSample(std::span<const JunctionDirectionInput>(dirs.data(),count));
                    for(std::size_t target=0;target<count;++target){
                        if(ids[target]==id)continue;
                        const auto& t=layout.blocks()[ids[target]];
                        const auto te=f[target].end;const auto tj=te==End::inlet?std::size_t{0}:t.cells-1;
                        const double scale=dt*axialSign(te)/t.dx;
                        const auto flux=tangent.faces[target].flux;
                        add(t.areaOffset+tj,col,scale*flux.dArea);
                        add(t.flowOffset+tj,col,scale*flux.dMomentum);
                    }
                }
            };
            endpointStencil(v,inlet,j,probe);
        }
    }
    std::vector<SchurEntry> out;out.reserve(entries.size());
    for(const auto& [key,value]:entries)if(value!=0.)out.push_back({key.first,key.second,value});
    return out;
}
CellBlockJacobi CellResidualEvaluator::cellBlockJacobi(std::span<const double> state,double dt) const {
    const auto& layout=impl->layout;layout.validateState(state);
    if(!std::isfinite(dt)||dt<=0.)throw std::invalid_argument("invalid preconditioner timestep");
    const auto& i=*impl->scratch->impl;
    std::vector<CellJacobiEntry> blocks;blocks.reserve(layout.size()/2);
    for(std::size_t k=0;k<layout.blocks().size();++k){
        const auto& b=layout.blocks()[k];auto& v=*i.plan->view()[k];
        for(std::size_t j=0;j<b.cells;++j){
            const auto ai=b.areaOffset+j,qi=b.flowOffset+j;
            const double a=state[ai],q=state[qi],c=v.getWaveSpeed(a,v.A0[j],v.beta[j],v.rho),u=q/a;
            if(!std::isfinite(c)||c<=0.||std::abs(u)>=c)throw std::runtime_error("inadmissible preconditioner state");
            const double wave=(std::abs(u)+c)/v.dx;
            blocks.push_back({ai,qi,1.+dt*wave,dt*v.Cf*u/a,1.+dt*(wave-v.Cf/a)});
        }
    }
    return CellBlockJacobi(layout,std::move(blocks));
}
VesselBlockTridiagonal CellResidualEvaluator::vesselBlockTridiagonal(std::span<const double> state,double dt) const {
    const auto& layout=impl->layout;layout.validateState(state);
    const auto& i=*impl->scratch->impl;
    std::vector<FrozenVesselCell> cells;cells.reserve(layout.size()/2);
    for(std::size_t k=0;k<layout.blocks().size();++k){
        const auto& b=layout.blocks()[k];auto& v=*i.plan->view()[k];
        for(std::size_t j=0;j<b.cells;++j){
            const double area=state[b.areaOffset+j],flow=state[b.flowOffset+j];
            cells.push_back({area,flow/area,v.getWaveSpeed(area,v.A0[j],v.beta[j],v.rho),v.Cf});
        }
    }
    return makeVesselBlockTridiagonal(layout,cells,dt);
}
StepResult CoupledNetwork::prepareCellBackwardEuler(double dt,std::span<const double> candidate,
    std::span<const PortCommand> commands,std::span<const double> residualScale,double tolerance){
    if(hasTrial())throw std::logic_error("BE preparation requires accepted network");
    if(!supportsCellResidual()||!std::isfinite(dt)||dt<=0.||
       !std::isfinite(tolerance)||tolerance<=0.||tolerance>1e-6)
        throw std::invalid_argument("unsupported or invalid BE preparation");
    const double target=time()+dt;
    auto& live=*impl;
    if(!std::isfinite(target)||target<=time()||live.clock.step==std::numeric_limits<std::uint64_t>::max())
        throw std::invalid_argument("unrepresentable BE endpoint");
    auto evaluator=makeCellResidualEvaluator();
    const auto& layout=evaluator->layout();layout.validateVector(residualScale);
    const auto previous=committedCellState();
    const auto rhs=evaluator->evaluate(candidate,commands);
    const auto residual=backwardEulerCellResidual(layout,candidate,previous,rhs.rhs,dt);
    for(std::size_t j=0;j<residual.size();++j)
        if(residualScale[j]<=0.||std::abs(residual[j]/residualScale[j])>tolerance)
            throw std::runtime_error("BE candidate failed scaled residual gate");
    auto& scratch=*evaluator->impl->scratch->impl;
    StepResult result{time(),target,volume(),scratch.currentVolume(),0.,0.,{}};
    result.substeps=1;result.ports.resize(rhs.ports.size());
    for(std::size_t j=0;j<rhs.ports.size();++j){
        auto& p=result.ports[j];p.node=ports()[j].node;p.fluxState=rhs.ports[j];
        p.outwardVolume=dt*p.fluxState.outflow;p.meanPressure=p.fluxState.pressure;
        p.outwardPressureWork=p.outwardVolume*p.meanPressure;
        if(!std::isfinite(p.outwardVolume)||!std::isfinite(p.outwardPressureWork))
            throw std::runtime_error("nonfinite BE exchange");
        result.outwardVolume+=p.outwardVolume;
    }
    result.volumeResidual=result.volumeAfter-result.volumeBefore+result.outwardVolume;
    if(!std::isfinite(result.volumeResidual)||
       std::abs(result.volumeResidual)>1e-15+1e-10*std::max(result.volumeAfter,result.volumeBefore))
        throw std::runtime_error("BE candidate failed inventory gate");
    Impl::Trial trial;trial.next=live.clock;trial.next.tstart=target;trial.next.dt=dt;++trial.next.step;
    trial.volume=result.volumeAfter;trial.history=JunctionHistory::capture(live.nodes);
    trial.saved.reserve(live.plan->view().size());
    std::vector<SavedVessel> ready;ready.reserve(scratch.plan->view().size());
    for(std::size_t k=0;k<live.plan->view().size();++k){
        trial.saved.emplace_back(*live.plan->view()[k]);
        auto& v=*scratch.plan->view()[k];v.maxCharacteristicSpeed=0.;v.badCell=-1;
        for(int j=0;j<v.M;++j){
            v.U[j]=v.Qold[j]/v.Aold[j];v.c[j]=v.getWaveSpeed(v.Aold[j],v.A0[j],v.beta[j],v.rho);
            const double speed=std::abs(v.U[j])+v.c[j];
            if(!std::isfinite(speed)||speed<=0.)throw std::runtime_error("invalid BE diagnostic");
            v.maxCharacteristicSpeed=std::max(v.maxCharacteristicSpeed,speed);
        }
        if(v.trackC0D)v.updateC0D();
        v.sampleDerived(dt);
        for(int j=0;j<v.M;++j)if(!std::isfinite(v.P[j])||!std::isfinite(v.WSS[j]))
            throw std::runtime_error("nonfinite BE derived field");
        ready.emplace_back(v);
    }
    trial.maxDt=scratch.limit();scratch.plan->validateState(trial.next);
    // All potentially throwing work completed on scratch. Publish trial
    // fields using the same nonthrowing span-copy path as rollback.
    live.trial.emplace(std::move(trial));
    for(std::size_t k=0;k<ready.size();++k)ready[k].restore(*live.plan->view()[k]);
    return result;
}
std::vector<VesselCfl> CoupledNetwork::committedCfl() const {
    if(hasTrial())throw std::logic_error("CFL diagnostics require committed state");
    std::vector<VesselCfl> out;
    for(auto* v:impl->plan->view())out.push_back({v->name,static_cast<std::size_t>(v->M),impl->clock.CFL*v->getMinDtLocal()});
    return out;
}
bool CoupledNetwork::supportsLocalTime() const {
    if (impl->shockMethod || impl->plan->accelerator()) return false;
    if (impl->junctions->enabled() || impl->cuff->enabled()) return false;
    for(const auto& node:impl->nodes)if(node.boundaryType==NodeBase::STENOSIS)return false;
    for(const auto* v:impl->plan->view())if(v->visco)return false;
    return true;
}
LocalStepResult CoupledNetwork::trialLocalPressureWaveform(double dt,const PressureWaveform& pressure,
                                                         double fraction,std::size_t maxTicks) {
    rollback();pressure.validate(ports().size());
    std::vector<PortCommand> commands;commands.reserve(ports().size());
    for(std::size_t k=0;k<ports().size();++k)
        commands.push_back({ports()[k].node,Control::pressure,pressure.center[k]});
    return trialLocalImpl(dt,commands,fraction,maxTicks,{},&pressure);
}
LocalStepResult CoupledNetwork::trialLocalWindow(double dt,std::span<const PortCommand> commands,
                                                double fraction,std::size_t maxTicks) {
    return trialLocalImpl(dt,commands,fraction,maxTicks,{});
}
LocalStepResult CoupledNetwork::trialLocalLoadedWindow(double dt,double input,std::span<const Outlet> loads,
                                                      double fraction,std::size_t maxTicks) {
    rollback();
    const auto count=std::count_if(ports().begin(),ports().end(),[](const auto& p){return p.end==End::outlet;});
    if(loads.empty()||loads.size()!=static_cast<std::size_t>(count)||ports().size()!=loads.size()+1||!std::isfinite(input))
        throw std::invalid_argument("LTS requires one inlet and one R/RCR load per outlet");
    for(const auto& l:loads){l.law.validate();if(!std::isfinite(l.pc)||!std::isfinite(l.q))throw std::invalid_argument("invalid LTS load state");}
    std::vector<PortCommand> commands;
    for(const auto& p:ports())commands.push_back({p.node,p.end==End::inlet?Control::outflow:Control::impedance,p.end==End::inlet?-input:0.});
    return trialLocalImpl(dt,commands,fraction,maxTicks,loads);
}
LocalStepResult CoupledNetwork::trialLocalImpl(double dt,std::span<const PortCommand> commands,
                                              double fraction,std::size_t maxTicks,std::span<const Outlet> loads,
                                              const PressureWaveform* waveform) {
    rollback();auto& i=*impl;const auto& vessels=i.plan->view();
    if(i.plan->accelerator())throw std::invalid_argument("CUDA requires synchronous substeps");
    if(i.shockMethod)throw std::invalid_argument("shock schemes require synchronous substeps");
    if(i.junctions->enabled() || i.cuff->enabled()) throw std::invalid_argument("JRS requires synchronous substeps");
    for(const auto& node:i.nodes)if(node.boundaryType==NodeBase::STENOSIS)
        throw std::invalid_argument("LTS stenosis history is not qualified");
    const double start=time(),target=start+dt;
    if(!std::isfinite(dt)||dt<=0||!std::isfinite(target)||target<=start)
        throw std::invalid_argument("LTS requires representable time");
    if(waveform&&!loads.empty())throw std::invalid_argument("LTS waveform and loads are exclusive");
    if(commands.size()!=i.ports.size())throw std::invalid_argument("one LTS command per port required");
    std::vector<const PortCommand*> ordered(i.ports.size(),nullptr);
    for(const auto& command:commands) {
        const auto pos=std::find_if(i.ports.begin(),i.ports.end(),[&](const PortInfo& p){return p.node==command.node;});
        if(pos==i.ports.end()||ordered[pos-i.ports.begin()]||!std::isfinite(command.value)||
           (command.control!=Control::pressure&&command.control!=Control::outflow&&command.control!=Control::absorbing&&
            (loads.empty()||command.control!=Control::impedance)))
            throw std::invalid_argument("invalid LTS port command; held pressure, flow or absorbing only");
        ordered[pos-i.ports.begin()]=&command;
    }
    Vector limits;std::size_t maxCells=0,totalCells=0;
    for(auto* v:vessels) {
        if(v->visco)throw std::invalid_argument("LTS viscoelastic history is not qualified");
        limits.push_back(i.clock.CFL*v->getMinDtLocal());
        maxCells=std::max(maxCells,static_cast<std::size_t>(v->M));totalCells+=v->M;
    }
    const auto schedule=planLocalTime(dt,limits,fraction,maxTicks);
    std::vector<std::size_t> strides;strides.reserve(vessels.size());
    for(std::size_t k=0;k<vessels.size();++k)strides.push_back(schedule.stride(k));
    if(schedule.ticks>std::numeric_limits<std::uint64_t>::max()-i.clock.step||
       totalCells>std::numeric_limits<std::size_t>::max()/schedule.ticks||
       i.nodes.size()>std::numeric_limits<std::size_t>::max()/schedule.ticks)
        throw std::runtime_error("LTS step or work count overflow");
    int workers=1;
#ifdef _OPENMP
    if(i.parallel)workers=std::min(omp_get_max_threads(),static_cast<int>(vessels.size()));
#endif
    std::vector<Workspace> scratch;for(int k=0;k<workers;++k)scratch.emplace_back(maxCells);
    std::vector<std::exception_ptr> errors(vessels.size());
    auto forVessels=[&](auto action) {
        std::fill(errors.begin(),errors.end(),nullptr);
#ifdef _OPENMP
        const int teamSize = workers;
#pragma omp parallel for schedule(static) num_threads(teamSize) if(teamSize>1)
#endif
        for(int k=0;k<static_cast<int>(vessels.size());++k) {
            try {
                int worker=0;
#ifdef _OPENMP
                worker=omp_get_thread_num();
#endif
                action(static_cast<std::size_t>(k),scratch[worker]);
            }catch(...){errors[k]=std::current_exception();}
        }
        for(auto& e:errors)if(e)std::rethrow_exception(e);
    };
    std::vector<BoundaryFluxRegister> registers(vessels.size());
    // Cache never crosses a trial/rollback/checkpoint boundary.
    std::vector<std::optional<JunctionKey>> keys(i.reuseLocalJunctions?i.nodes.size():0);
    std::vector<unsigned char> active(i.reuseLocalJunctions?i.nodes.size():0,1);
    Vector localH(vessels.size()),localResidual(vessels.size());
    Impl::Trial saved;saved.next=i.clock;saved.saved.reserve(vessels.size());
    for(auto* v:vessels)saved.saved.emplace_back(*v);
    saved.history=JunctionHistory::capture(i.nodes);
    i.trial.emplace(std::move(saved));
    try {
        LocalStepResult result{};auto& r=result.step;
        r.startTime=start;r.endTime=target;r.volumeBefore=volume();r.ports.resize(i.ports.size());
        r.valves.resize(i.valves.size());
        for(const auto& l:loads)result.loads.push_back({l});
        std::vector<long double> distal(loads.size(),0.L);
        result.vesselUpdates.assign(vessels.size(),0);
        result.synchronousCellUpdates=totalCells*schedule.ticks;
        auto& clock=i.trial->next;
        for(std::size_t tick=0;tick<schedule.ticks;++tick) {
            const double a=windowEndpoint(start,dt,tick,schedule.ticks),b=windowEndpoint(start,dt,tick+1,schedule.ticks),h=b-a;
            if(!std::isfinite(h)||h<=0||a!=clock.tstart)throw std::runtime_error("unrepresentable LTS microtick");
            forVessels([&](std::size_t k,Workspace& work) {
                const auto stride=strides[k];if(tick%stride)return;
                auto& v=*vessels[k];const double step=windowEndpoint(start,dt,tick+stride,schedule.ticks)-a;
                if(!std::isfinite(step)||step<=0||step>i.clock.CFL*v.getMinDtLocal())
                    throw std::runtime_error("local vessel CFL violation");
                localH[k]=step;v.dataToOld();
                v.reconstructCellBoundaryValue(v.Qold,v.Aold,
#ifdef USE_TRANSPORT
                    v.Psi,
#endif
                    step,work.reconstruction);
                for(int j=0;j<v.M;++j) {
                    if(!std::isfinite(v.cellAl_hat[j])||v.cellAl_hat[j]<=0||
                       !std::isfinite(v.cellAr_hat[j])||v.cellAr_hat[j]<=0||
                       !std::isfinite(v.cellQl_hat[j])||!std::isfinite(v.cellQr_hat[j]))
                        throw std::runtime_error("invalid LTS reconstructed state");
                    for(int side=0;side<2;++side) {
                        const int face=j+side;const double area=side?v.cellAr_hat[j]:v.cellAl_hat[j];
                        const double q=side?v.cellQr_hat[j]:v.cellQl_hat[j];
                        const double speed=std::abs(q/area)+v.getWaveSpeed(area,v.A0Interface[face],v.betaInterface[face],v.rho);
                        if(!std::isfinite(speed)||speed<=0||step>i.clock.CFL*v.dx/speed)
                            throw std::runtime_error("LTS reconstructed face CFL violation");
                    }
                }
            });
            clock.tstart=b;clock.dt=h;++clock.step;
            for(std::size_t k=0;k<i.nodes.size();++k) {
                const auto& node=i.nodes[k];
                if(node.boundaryType==NodeBase::COUPLED)continue;
                const bool hit=i.reuseLocalJunctions&&reusableJunction(node)&&keys[k]&&
                               *keys[k]==junctionKey(*i.plan,node);
                if(i.reuseLocalJunctions)active[k]=!hit;
                if(hit)++result.junctionReuses;else ++result.junctionSolves;
            }
            solveNodesInTeam(i.plan->data(),i.nodes,clock,{},true,active);
            // A reused node is not exempt from the full microtick audit.
            refineInternalNodes(*i.plan,i.nodes,active);
            auditInternalNodes(*i.plan,i.nodes,h,i.clock.CFL);
            if(i.reuseLocalJunctions)for(std::size_t k=0;k<i.nodes.size();++k)
                if(active[k]&&reusableJunction(i.nodes[k]))keys[k]=junctionKey(*i.plan,i.nodes[k]);
            // Internal check valves have no history. Resolve once on each
            // shared microtick, publish equal axial mass flux on both faces,
            // and let the full local-interval face CFL audit below reject.
            for(std::size_t k=0;k<i.valves.size();++k) {
                const auto& valve=i.valves[k];
                auto& up=*vessels[valve.upstream];auto& down=*vessels[valve.downstream];
                const auto sample=solveVenousValve(valve.law,up.rho,
                    [&](double q){return resolve(up,End::outlet,{valve.node,Control::outflow,q});},
                    [&](double q){return resolve(down,End::inlet,{valve.node,Control::outflow,q});});
                up.AMStar=sample.upstream.area;up.QMStar=sample.flow;
                down.A0Star=sample.downstream.area;down.Q0Star=sample.flow;
                auto& ledger=r.valves[k];ledger.node=valve.node;ledger.last=sample;
                ledger.forwardVolume+=h*sample.flow;
                ledger.dissipatedHeadWork+=h*sample.lossPower;
                if(sample.open)ledger.openDuration+=h;
                if(!std::isfinite(ledger.forwardVolume)||!std::isfinite(ledger.dissipatedHeadWork)||
                   !std::isfinite(ledger.openDuration))throw std::runtime_error("nonfinite LTS valve ledger");
            }
            std::size_t loadIndex=0;
            for(std::size_t k=0;k<i.ports.size();++k) {
                const auto& port=i.ports[k];auto command=*ordered[k];
                const double coordinate=2.*((a-start)+.5*h)/(target-start)-1.;
                if(waveform)command.value=waveform->at(k,coordinate);
                if(command.control==Control::impedance) {
                    const auto& l=result.loads.at(loadIndex).final;
                    const auto affine=trialLoad(l.law,l.pc,0.,h);
                    command.value=affine.pressure;command.impedance=affine.dPressureDFlow;
                }
                const auto sample=resolve(*vessels[i.vesselIds[k]],port.end,command);
                if(command.control==Control::impedance) {
                    auto& e=result.loads.at(loadIndex);auto& l=e.final;
                    const auto state=trialLoad(l.law,l.pc,sample.outflow,h);
                    const double dp=std::abs(sample.pressure-state.pressure);
                    const double volume=h*sample.outflow;
                    if(!std::isfinite(dp)||dp>1e-5||std::abs(volume-state.storageChange-state.distalVolume)>1e-18+1e-12*std::abs(volume))
                        throw std::runtime_error("local R/RCR microtick closure failed");
                    e.maxPressureResidual=std::max(e.maxPressureResidual,dp);
                    distal[loadIndex]+=state.distalVolume;l.pc=state.nextPc;l.q=sample.outflow;
                    ++loadIndex;
                }
                auto& e=r.ports[k];e.node=port.node;e.fluxState=sample;
                e.outwardVolume+=h*sample.outflow;e.meanPressure+=h*sample.pressure;
                e.outwardPressureWork+=h*sample.pressure*sample.outflow;
                const double s=2.*((a-start)+.5*h)/(target-start)-1.;
                e.outwardMoment+=s*h*sample.outflow;
            }
            // All connected domains see this one common node evaluation.
            // Check the full local interval against the strongest face speed.
            for(std::size_t k=0;k<vessels.size();++k) {
                auto& v=*vessels[k];
                const auto speed=[&](int face,double area,double q) {
                    if(!std::isfinite(area)||area<=0||!std::isfinite(q))throw std::runtime_error("invalid LTS face state");
                    const double c=v.getWaveSpeed(area,v.A0Interface[face],v.betaInterface[face],v.rho);
                    const double s=std::abs(q/area)+c;
                    if(!std::isfinite(c)||c<=0||!std::isfinite(s)||localH[k]>i.clock.CFL*v.dx/s)
                        throw std::runtime_error("local face CFL violation");
                };
                speed(0,v.A0Star,v.Q0Star);speed(v.M,v.AMStar,v.QMStar);
                registers[k].add(h,{v.Q0Star,v.QMStar,
                    v.getFluxMomentum(v.Q0Star,v.A0Star,v.A0Interface[0],v.betaInterface[0],v.rho),
                    v.getFluxMomentum(v.QMStar,v.AMStar,v.A0Interface[v.M],v.betaInterface[v.M],v.rho)});
            }
            forVessels([&](std::size_t k,Workspace& work) {
                if((tick+1)%strides[k])return;
                const auto average=registers[k].finish(localH[k]);
                auto& v=*vessels[k];
                const auto inventory=[&] {long double vol=0;for(double a:v.Aold)vol+=static_cast<long double>(a)*v.dx;return vol;};
                const long double before=inventory();v.solverEuler(localH[k],work.euler,&average);
                const long double after=inventory();
                const double residual=double(after-before+static_cast<long double>(localH[k])*(average.rightA-average.leftA));
                if(!std::isfinite(residual)||std::abs(residual)>1e-19+1e-12L*std::max(before,after))
                    throw std::runtime_error("LTS vessel flux-register inventory failed");
                localResidual[k]=std::max(localResidual[k],std::abs(residual));
                ++result.vesselUpdates[k];
            });
            i.plan->validateState(clock);++r.substeps;
        }
        if(result.vesselUpdates!=schedule.updates||clock.tstart!=target)
            throw std::logic_error("incomplete LTS synchronization");
        for(std::size_t k=0;k<vessels.size();++k) {
            result.cellUpdates+=result.vesselUpdates[k]*vessels[k]->M;
            result.maxLocalVolumeResidual=std::max(result.maxLocalVolumeResidual,localResidual[k]);
        }
        for(auto& e:r.ports) {
            r.outwardVolume+=e.outwardVolume;e.meanPressure/=(target-start);
            if(!std::isfinite(e.outwardVolume)||!std::isfinite(e.meanPressure)||
               !std::isfinite(e.outwardPressureWork)||!std::isfinite(e.outwardMoment))
                throw std::runtime_error("nonfinite LTS port integral");
        }
        // Recompute each RCR inventory from actual endpoint pressures.
        std::size_t loadIndex=0;
        for(std::size_t k=0;k<i.ports.size();++k)if(!loads.empty()&&i.ports[k].end==End::outlet) {
            auto& e=result.loads.at(loadIndex);const auto& l=loads[loadIndex];
            e.distalVolume=double(distal[loadIndex]);e.storageChange=l.law.compliance*(e.final.pc-l.pc);
            const double volume=r.ports[k].outwardVolume;
            if(!std::isfinite(e.distalVolume)||!std::isfinite(e.storageChange)||
               std::abs(volume-e.storageChange-e.distalVolume)>1e-16+1e-11*std::abs(volume))
                throw std::runtime_error("local R/RCR macro inventory failed");
            ++loadIndex;
        }
        r.volumeAfter=i.currentVolume();r.volumeResidual=r.volumeAfter-r.volumeBefore+r.outwardVolume;
        const double tolerance=1e-18+1e-11*std::max(r.volumeBefore,r.volumeAfter);
        if(!std::isfinite(r.volumeResidual)||std::abs(r.volumeResidual)>tolerance)
            throw std::runtime_error("LTS synchronization inventory failed");
        i.trial->volume=r.volumeAfter;i.trial->maxDt=i.limit();return result;
    }catch(...){rollback();throw;}
}
Matrix CoupledNetwork::flowResponse(double dt,const Vector& flows,const Vector& scales,double fraction) {
    rollback();
    try {
        finiteVector(flows,ports().size()); finiteVector(scales,ports().size());
        auto evaluate=[&](const Vector& q) {
            std::vector<PortCommand> commands;
            for (std::size_t k=0;k<q.size();++k) commands.push_back({ports()[k].node,Control::outflow,q[k]});
            auto trial=trialWindow(dt,commands,fraction);
            Vector p; for(const auto& r:trial.ports) p.push_back(r.meanPressure);
            return p;
        };
        auto J=responseJacobian(flows,scales,evaluate);
        rollback(); return J;
    } catch (...) { rollback(); throw; }
}
} // namespace eon::cardio1d
