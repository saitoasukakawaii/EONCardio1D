#pragma once
#include "CoupledNetwork.hpp"
#include "AnalyticNewton.hpp"
#include "CoupledSchur.hpp"
#include "SparseJunctionCorrection.hpp"
#include <functional>
#include <map>
#include <set>

namespace eon::cardio1d {
// Experimental adapter to EONCardio0D's smooth ResidualNetwork::system().
// The callback is a mandatory caller-supplied smoothness qualification:
// a diode switching surface or other non-smooth 0D law is not certified.
struct MonolithicZeroD {
    std::vector<bool> differential;
    Vector residualScale;
    std::function<Vector(double,const Vector&,const Vector&)> residual;
    std::function<Matrix(double,const Vector&,const Vector&,double)> jacobian;
    std::function<bool(double,const Vector&)> smooth;
    std::vector<std::size_t> storage;
    std::size_t externalLedger;
};
struct StoragePortBinding {std::size_t portNode,pressure,volume;};
struct MonolithicState {double time=0.;Vector x;}; // 0D mmHg, mL, s
template<class ResidualNetwork>
MonolithicZeroD residualNetworkAdapter(const ResidualNetwork& model,
    std::function<bool(double,const Vector&)> smooth){
    const auto sys=model.system();MonolithicZeroD out{sys.differential,sys.residual_scale,sys.residual,sys.jacobian,
        std::move(smooth),{},model.dof("external_net_ml")};
    for(const auto& name:model.names())if(name.rfind("V_",0)==0)out.storage.push_back(model.dof(name));
    return out;
}
template<class ResidualNetwork>
StoragePortBinding storagePort(const ResidualNetwork& model,std::size_t portNode,const std::string& node){
    return {portNode,model.dof("P_"+node),model.dof("V_"+node)};
}
enum class MonolithicPreconditioner { cellJacobi, vesselTridiagonal, vesselSchur, junctionSchur, junctionSparseSchur };
struct MonolithicVolumeAudit {double change1DMl,change0DMl,externalMl,defectMl,scaleMl;};
enum class ZeroDCoordinates { absolute, differentialIncrements };
class MonolithicBE {
    ZeroDCoordinates coordinates_;
    std::unique_ptr<CellResidualEvaluator> evaluator_;
    MonolithicZeroD zero_;
    std::vector<StoragePortBinding> bindings_;
    Vector old1_,old0_,scale_;
    double start_,end_,dt_;
    std::string checkpoint_;
    std::size_t n1()const noexcept{return old1_.size();}
    std::size_t n0()const noexcept{return old0_.size();}
    Vector zpart(const Vector& x)const{return Vector(x.begin()+n1(),x.end());}
    bool increment(std::size_t j)const{
        return coordinates_==ZeroDCoordinates::differentialIncrements&&zero_.differential[j];
    }
    double physical(const Vector& x,std::size_t j)const{
        return increment(j)?old0_[j]+x[n1()+j]:x[n1()+j];
    }
    Vector physicalZero(const Vector& x)const{
        Vector z(n0());
        for(std::size_t j=0;j<n0();++j)z[j]=physical(x,j);
        return z;
    }
    Vector derivative(const Vector& x)const{
        Vector d(n0());
        for(std::size_t j=0;j<n0();++j)if(zero_.differential[j])
            d[j]=(increment(j)?x[n1()+j]:x[n1()+j]-old0_[j])/dt_;
        finiteVector(d,n0());return d;
    }
    std::vector<PortCommand> commands(const Vector& z)const{
        std::vector<PortCommand> out;out.reserve(bindings_.size());
        for(const auto& b:bindings_)out.push_back({b.portNode,Control::pressure,pressureToSI(z[b.pressure])});
        return out;
    }
    Matrix zeroJacobian(const Vector& x)const{
        const auto z=physicalZero(x);
        if(!zero_.smooth(end_,z))throw std::runtime_error("0D state is not qualified smooth");
        auto j=zero_.jacobian(end_,z,derivative(x),1./dt_);
        if(j.size()!=n0())throw std::logic_error("0D Jacobian shape");
        for(const auto& row:j)finiteVector(row,n0());
        return j;
    }
public:
    MonolithicBE(const CoupledNetwork& network,MonolithicState previous,double dt,
        MonolithicZeroD zero,std::vector<StoragePortBinding> bindings,Vector scale1,
        ZeroDCoordinates coordinates=ZeroDCoordinates::absolute):
        coordinates_(coordinates),
        evaluator_(network.makeCellResidualEvaluator()),zero_(std::move(zero)),
        old1_(network.committedCellState()),old0_(std::move(previous.x)),scale_(std::move(scale1)),
        start_(network.time()),end_(start_+dt),dt_(dt),checkpoint_(network.checkpointCommitted()){
        if(!std::isfinite(dt_)||dt_<=0.||!std::isfinite(end_)||end_<=start_||previous.time!=start_||
           !n0()||zero_.differential.size()!=n0()||zero_.residualScale.size()!=n0()||
           !zero_.residual||!zero_.jacobian||!zero_.smooth||zero_.externalLedger>=n0()||
           !zero_.differential[zero_.externalLedger]||zero_.storage.empty())
            throw std::invalid_argument("invalid monolithic previous state or zero-D contract");
        finiteVector(old0_,n0());finiteVector(scale_,n1());finiteVector(zero_.residualScale,n0());
        std::set<std::size_t> storage;
        for(auto k:zero_.storage)if(k>=n0()||k==zero_.externalLedger||!zero_.differential[k]||
           !storage.insert(k).second||old0_[k]<0.)throw std::invalid_argument("invalid 0D storage map");
        if(bindings.size()!=evaluator_->ports().size())throw std::invalid_argument("one storage binding per external port");
        std::map<std::size_t,std::size_t> pressureToVolume,volumeToPressure;
        for(const auto& p:evaluator_->ports()){
            const auto b=std::find_if(bindings.begin(),bindings.end(),[&](const auto& b){return b.portNode==p.node;});
            if(b==bindings.end()||b->pressure>=n0()||zero_.differential[b->pressure]||!storage.count(b->volume))
                throw std::invalid_argument("invalid monolithic storage port binding");
            auto [pi,pnew]=pressureToVolume.emplace(b->pressure,b->volume);
            auto [vi,vnew]=volumeToPressure.emplace(b->volume,b->pressure);
            if(pi->second!=b->volume||vi->second!=b->pressure)throw std::invalid_argument("inconsistent storage pair");
            bindings_.push_back(*b);
        }
        scale_.insert(scale_.end(),zero_.residualScale.begin(),zero_.residualScale.end());
        for(double s:scale_)if(s<=0.)throw std::invalid_argument("nonpositive monolithic residual scale");
    }
    const Vector& residualScale()const noexcept{return scale_;}
    // Solver vectors use increments only for differential 0D entries.
    // Directions are unchanged by this translation of the origin.
    Vector previous()const{
        auto x=old1_;
        for(std::size_t j=0;j<n0();++j)x.push_back(increment(j)?0.:old0_[j]);
        return x;
    }
    Vector physicalState(Vector x)const{
        finiteVector(x,n1()+n0());
        for(std::size_t j=0;j<n0();++j)x[n1()+j]=physical(x,j);
        finiteVector(x,n1()+n0());return x;
    }
    bool admissible(const Vector& x)const{
        if(x.size()!=n1()+n0()||!std::all_of(x.begin(),x.end(),[](double a){return std::isfinite(a);}))return false;
        for(const auto& b:evaluator_->layout().blocks())for(std::size_t j=0;j<b.cells;++j)
            if(x[b.areaOffset+j]<=0.)return false;
        for(std::size_t j=0;j<n0();++j)if(!std::isfinite(physical(x,j)))return false;
        for(auto k:zero_.storage)if(physical(x,k)<0.)return false;
        return true;
    }
    Vector residual(const Vector& x){
        if(!admissible(x))throw std::runtime_error("inadmissible monolithic candidate");
        const auto z=physicalZero(x);const auto cmd=commands(z);
        if(!zero_.smooth(end_,z))throw std::runtime_error("0D state is not qualified smooth");
        const auto cells=std::span<const double>(x).first(n1());
        const auto l=evaluator_->evaluate(cells,cmd);
        auto r=backwardEulerCellResidual(evaluator_->layout(),cells,old1_,l.rhs,dt_);
        auto f=zero_.residual(end_,z,derivative(x));finiteVector(f,n0());
        // 1D outward volume enters 0D storage. Never add internal exchange
        // to the 0D external-volume ledger.
        for(std::size_t j=0;j<bindings_.size();++j)f[bindings_[j].volume]-=flowToMlPerSecond(l.ports[j].outflow);
        r.insert(r.end(),f.begin(),f.end());finiteVector(r,n1()+n0());return r;
    }
    Vector jvp(const Vector& x,const Vector& v){
        return linearize(x,v,false);
    }
    // Fixed generalized derivative for Newton, including MC plateaus and exact active ties.
    Vector newtonJvp(const Vector& x,const Vector& v){
        return linearize(x,v,true);
    }
private:
    Vector linearize(const Vector& x,const Vector& v,bool selectNewtonMC){
        if(!admissible(x))throw std::runtime_error("inadmissible monolithic linearization");
        finiteVector(v,n1()+n0());const auto z=physicalZero(x),dz=zpart(v);const auto cmd=commands(z);
        std::vector<CellPortCommandDirection> dc;dc.reserve(bindings_.size());
        for(const auto& b:bindings_)dc.push_back({pressureToSI(dz[b.pressure]),0.});
        const auto cells=std::span<const double>(x).first(n1()),d=std::span<const double>(v).first(n1());
        const auto l=evaluator_->evaluateDirection(cells,cmd,d,dc,selectNewtonMC);
        if(!l.krylovLinear)throw std::runtime_error("nonsmooth 1D branch is not a linear Krylov JVP");
        auto r=backwardEulerCellDirection(evaluator_->layout(),d,l.rhsDirection,dt_);
        const auto J=zeroJacobian(x);Vector f(n0(),0.);
        for(std::size_t i=0;i<n0();++i)for(std::size_t j=0;j<n0();++j)f[i]+=J[i][j]*dz[j];
        for(std::size_t j=0;j<bindings_.size();++j)f[bindings_[j].volume]-=flowToMlPerSecond(l.ports[j].dOutflow);
        r.insert(r.end(),f.begin(),f.end());finiteVector(r,n1()+n0());return r;
    }
public:
    PhysicalInverse freezeBlockJacobi(const Vector& x)const{
        if(!admissible(x))throw std::runtime_error("inadmissible block Jacobi state");
        auto cells=evaluator_->cellBlockJacobi(std::span<const double>(x).first(n1()),dt_);
        CachedDenseLU factor(zeroJacobian(x));const auto n=n1(),m=n0();
        // Freeze the small 0D factor once per Newton iteration.
        return [cells=std::move(cells),factor=std::move(factor),n,m](const Vector& rhs){
            finiteVector(rhs,n+m);auto out=cells.apply(std::span<const double>(rhs).first(n));
            const auto z=factor.solve(Vector(rhs.begin()+n,rhs.end()));
            out.insert(out.end(),z.begin(),z.end());return out;
        };
    }
    PhysicalInverse freezeVesselTridiagonal(const Vector& x)const{
        if(!admissible(x))throw std::runtime_error("inadmissible vessel preconditioner state");
        auto cells=evaluator_->vesselBlockTridiagonal(std::span<const double>(x).first(n1()),dt_);
        CachedDenseLU factor(zeroJacobian(x));const auto n=n1(),m=n0();
        return [cells=std::move(cells),factor=std::move(factor),n,m](const Vector& rhs){
            finiteVector(rhs,n+m);auto out=cells.apply(std::span<const double>(rhs).first(n));
            const auto z=factor.solve(Vector(rhs.begin()+n,rhs.end()));
            out.insert(out.end(),z.begin(),z.end());return out;
        };
    }
    // Local endpoint columns replace the full-network basis JVP sweep.
    // The actual Krylov operator remains the full coupled analytic JVP.
private:
    PhysicalInverse freezeSchur(const Vector& x,MonolithicPreconditioner pc,SparseEndpointStats* stats){
        if(!admissible(x))throw std::runtime_error("inadmissible Schur state");
        const auto n=n1(),m=n0();
        auto cells=evaluator_->vesselBlockTridiagonal(std::span<const double>(x).first(n),dt_);
        const auto z=physicalZero(x);const auto cmd=commands(z);
        auto d=zeroJacobian(x);
        const auto columns=evaluator_->pressurePortColumns(std::span<const double>(x).first(n),cmd);
        std::vector<PressureBindingIndices> indices;indices.reserve(bindings_.size());
        for(const auto& b:bindings_)indices.push_back({b.pressure,b.volume});
        auto blocks=assemblePressureCoupling(n,m,dt_,pressureToSI(1.),flowToMlPerSecond(1.),
            columns,indices,std::move(d));
        FrozenCoupledSchur::Inverse cellInverse;SparseEndpointStats localStats{};
        if(pc==MonolithicPreconditioner::junctionSchur||pc==MonolithicPreconditioner::junctionSparseSchur){
            auto cross=evaluator_->junctionCrossEntries(std::span<const double>(x).first(n),cmd,dt_);
            if(pc==MonolithicPreconditioner::junctionSparseSchur){
                auto corrected=makeSparseJunctionCorrection(std::move(cells),std::move(cross));
                localStats=corrected.stats();
                cellInverse=[corrected=std::move(corrected)](const Vector& r){return corrected.apply(r);};
            }else{
                FrozenJunctionCorrection corrected(n,[cells=std::move(cells)](const Vector& r){return cells.apply(r);},std::move(cross));
                cellInverse=[corrected=std::move(corrected)](const Vector& r){return corrected.apply(r);};
            }
        }else cellInverse=[cells=std::move(cells)](const Vector& r){return cells.apply(r);};
        FrozenCoupledSchur factor(std::move(cellInverse),std::move(blocks.b),std::move(blocks.c),std::move(blocks.d));
        PhysicalInverse out=[factor=std::move(factor)](const Vector& rhs){return factor.apply(rhs);};
        if(stats)*stats=localStats;
        return out;
    }
public:
    PhysicalInverse freezeVesselSchur(const Vector& x,bool junctionCorrection=false){
        return freezeSchur(x,junctionCorrection?MonolithicPreconditioner::junctionSchur:MonolithicPreconditioner::vesselSchur,nullptr);
    }
    PhysicalInverse freezeSparseJunctionSchur(const Vector& x,SparseEndpointStats* stats=nullptr){
        return freezeSchur(x,MonolithicPreconditioner::junctionSparseSchur,stats);
    }
    AnalyticNewtonResult solve(Vector guess,const Vector& xScale,double tolerance=1e-10,const KrylovOptions& options={},
                               MonolithicPreconditioner pc=MonolithicPreconditioner::cellJacobi){
        if(pc!=MonolithicPreconditioner::cellJacobi&&pc!=MonolithicPreconditioner::vesselTridiagonal&&
           pc!=MonolithicPreconditioner::vesselSchur&&pc!=MonolithicPreconditioner::junctionSchur&&
           pc!=MonolithicPreconditioner::junctionSparseSchur)
            throw std::invalid_argument("unknown monolithic preconditioner");
        return analyticNewtonKrylov(std::move(guess),xScale,scale_,
            [&](const Vector& x){return residual(x);},
            [&](const Vector& x,const Vector& d){return newtonJvp(x,d);},
            [&](const Vector& x){
                if(pc==MonolithicPreconditioner::cellJacobi)return freezeBlockJacobi(x);
                if(pc==MonolithicPreconditioner::vesselTridiagonal)return freezeVesselTridiagonal(x);
                if(pc==MonolithicPreconditioner::junctionSparseSchur)return freezeSparseJunctionSchur(x);
                return freezeVesselSchur(x,pc==MonolithicPreconditioner::junctionSchur);
            },
            [&](const Vector& x){return admissible(x);},tolerance,options);
    }
    MonolithicVolumeAudit audit(const Vector& x)const{
        if(!admissible(x))throw std::runtime_error("inadmissible monolithic audit state");
        long double a=0.,b=0.,scale=0.;
        for(const auto& blk:evaluator_->layout().blocks())for(std::size_t j=0;j<blk.cells;++j){
            const auto k=blk.areaOffset+j;const long double term=1e6L*blk.dx*(static_cast<long double>(x[k])-old1_[k]);
            a+=term;scale+=std::abs(term);
        }
        for(auto k:zero_.storage){const long double term=static_cast<long double>(physical(x,k))-old0_[k];b+=term;scale+=std::abs(term);}
        const auto k=zero_.externalLedger;const long double ext=static_cast<long double>(physical(x,k))-old0_[k];
        scale+=std::abs(ext);
        MonolithicVolumeAudit out{double(a),double(b),double(ext),double(a+b-ext),double(scale)};
        for(double v:{out.change1DMl,out.change0DMl,out.externalMl,out.defectMl,out.scaleMl})
            if(!std::isfinite(v))throw std::runtime_error("nonfinite coupled volume audit");
        return out;
    }
    // Recheck both residuals and inventory, then prepare 1D before the
    // nonthrowing two-domain publication. No partial advance on rejection.
    StepResult accept(CoupledNetwork& network,MonolithicState& accepted,const Vector& candidate,
        double tolerance=1e-10,double absoluteVolumeMl=1e-7){
        if(network.hasTrial()||network.checkpointCommitted()!=checkpoint_||accepted.time!=start_||accepted.x!=old0_)
            throw std::logic_error("stale monolithic previous state");
        if(!std::isfinite(tolerance)||tolerance<=0.||tolerance>1e-6||
           !std::isfinite(absoluteVolumeMl)||absoluteVolumeMl<=0.)
            throw std::invalid_argument("invalid coupled acceptance tolerance");
        const auto r=residual(candidate);
        for(std::size_t k=0;k<r.size();++k)if(std::abs(r[k]/scale_[k])>tolerance)
            throw std::runtime_error("monolithic residual gate failed");
        const auto balance=audit(candidate);
        if(std::abs(balance.defectMl)>absoluteVolumeMl+1e-10*balance.scaleMl)
            throw std::runtime_error("monolithic total volume gate failed");
        auto z=physicalZero(candidate);const auto cmd=commands(z);
        auto result=network.prepareCellBackwardEuler(dt_,std::span<const double>(candidate).first(n1()),cmd,
            std::span<const double>(scale_).first(n1()),tolerance);
        network.commitPrepared();accepted.x.swap(z);accepted.time=end_;
        return result;
    }
};

// Opt-in work controller for one BE step. The caller owns the end-time
// schedule and any accuracy restrictions. Only iteration limits are retried.
struct MonolithicStepControl {
    double minDt,maxDt;
    std::size_t maxRetries=8;
};
struct MonolithicStepResult {
    StepResult step;
    double acceptedDt,nextDt;
    std::size_t retries,newtonIterations,linearIterations;
};
inline double initialMonolithicDt(const CoupledNetwork& network,double requestedDt,
    const MonolithicStepControl& control){
    if(!std::isfinite(requestedDt)||!std::isfinite(control.minDt)||!std::isfinite(control.maxDt)||
       control.minDt<=0.||control.maxDt<control.minDt||requestedDt<control.minDt)
        throw std::invalid_argument("invalid monolithic step bounds");
    if(network.hasTrial())throw std::logic_error("pending trial before monolithic advance");
    return std::min(requestedDt,control.maxDt);
}
inline MonolithicStepResult advanceMonolithicBE(CoupledNetwork& network,MonolithicState& state,
    double requestedDt,const MonolithicZeroD& zero,const std::vector<StoragePortBinding>& bindings,
    const Vector& cellScale,const Vector& xScale,const MonolithicStepControl& control,
    const KrylovOptions& options={},MonolithicPreconditioner pc=MonolithicPreconditioner::cellJacobi){
    double h=initialMonolithicDt(network,requestedDt,control);
    for(std::size_t retries=0;;++retries){
        MonolithicBE problem(network,state,h,zero,bindings,cellScale);
        AnalyticNewtonResult solved;
        try{
            solved=problem.solve(problem.previous(),xScale,1e-10,options,pc);
        }catch(const KrylovConvergenceError&){
            if(retries==control.maxRetries||h<=control.minDt)throw;
            h=std::max(control.minDt,h*.5);
            continue;
        }
        const auto work=solved.nonlinear.iterations;
        double next=h;
        if(work>=6)next=std::max(control.minDt,h*.5);
        else if(!retries&&work<=2)next=h>=control.maxDt*.5?control.maxDt:h*2.;
        return {problem.accept(network,state,solved.nonlinear.x),h,next,retries,work,solved.linearIterations};
    }
}
} // namespace eon::cardio1d
