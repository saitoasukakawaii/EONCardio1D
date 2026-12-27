#pragma once
#include "RK4Coupling.hpp"
#include "NewtonKrylov.hpp"

namespace eon::cardio1d {
// Unknowns: [center_1,...,center_m, amplitude_1,...,amplitude_m].
// Match both discrete flux moments against the shared basis 1,s. Because
// p is affine in s, both matched moments imply static pressure work balance.
// The common midpoint subgrid freezes pressure within each numerical step;
// this is NOT exact stage-varying RK4 forcing, nor a general fourth-order method.
struct WaveformCoupledStep {
    PressureCoupledStep step;
    PressureWaveform waveform;
    double maxMomentResidual;
    std::size_t evaluations=0, linearIterations=0;
};
inline PressureWaveform unpackWaveform(const Vector& x,std::size_t m) {
    finiteVector(x,2*m);
    return {Vector(x.begin(),x.begin()+m),Vector(x.begin()+m,x.end())};
}
inline Vector packWaveform(const PressureWaveform& p) {
    p.validate(p.center.size());Vector x=p.center;x.insert(x.end(),p.amplitude.begin(),p.amplitude.end());return x;
}
inline Vector repeatScale(const Vector& scale) {Vector x=scale;x.insert(x.end(),scale.begin(),scale.end());return x;}

template<class Distributed,class Lumped>
WaveformCoupledStep advanceWaveformClosedLoop(Distributed& one,Lumped& zero,double dt,
    const PressureWaveform& guess,const Vector& pressureScale,const Vector& flowScale,
    double cflFraction=.8,double tolerance=1e-9,double volumeTolerance=1e-12,
    std::size_t minimumSubsteps=4,const KrylovOptions* krylov=nullptr) {
    static_assert(noexcept(one.commitPrepared())&&noexcept(zero.commitPrepared())&&noexcept(one.rollback())&&noexcept(zero.rollback()));
    one.rollback();zero.rollback();
    const double t=one.time(),end=t+dt;const auto m=one.ports().size();
    if(!std::isfinite(t)||t!=zero.time()||!std::isfinite(dt)||dt<=0||!std::isfinite(end)||end<=t||
       !m||m!=zero.ports().size()||!std::isfinite(cflFraction)||cflFraction<=0||cflFraction>1||
       !std::isfinite(volumeTolerance)||volumeTolerance<=0)
        throw std::invalid_argument("incompatible waveform coupling controls");
    guess.validate(m);finiteVector(pressureScale,m);finiteVector(flowScale,m);
    for(std::size_t k=0;k<m;++k) if(one.ports()[k].node!=zero.ports()[k])throw std::invalid_argument("waveform port order mismatch");
    const auto nsub=waveformSubsteps(dt,std::min(cflFraction*one.maxDt(),zero.maxStep()),minimumSubsteps,10000,t);
    try {
        StepResult a{};PressureTrial b{};
        // Scale the second residual by the discrete norm of the affine basis.
        const double norm2=(1.-1./(double(nsub)*double(nsub)))/3.;
        std::size_t evaluations=0;
        auto residual=[&](const Vector& x){
            ++evaluations;
            const auto p=unpackWaveform(x,m);
            a=one.trialPressureWaveform(dt,p,nsub,cflFraction);b=zero.trialPressureWaveform(dt,p,nsub);
            if(a.startTime!=t||a.endTime!=end||b.startTime!=t||b.endTime!=end||a.substeps!=nsub||b.substeps!=nsub||
               a.ports.size()!=m||b.pressure!=p.center||b.portInwardVolume.size()!=m||b.portInwardMoment.size()!=m||b.portInwardPressureWork.size()!=m)
                throw std::logic_error("invalid shared waveform exchange record");
            Vector r(2*m);
            for(std::size_t k=0;k<m;++k){
                if(a.ports[k].node!=one.ports()[k].node)throw std::logic_error("waveform trial port order");
                r[k]=(a.ports[k].outwardVolume-b.portInwardVolume[k])/dt;
                r[m+k]=(a.ports[k].outwardMoment-b.portInwardMoment[k])/(dt*norm2);
            }
            return r;
        };
        NewtonResult n;std::size_t linearIterations=0;
        if(krylov){
            // Local frozen face impedance dP/dQ is the analytic inverse of
            // the 1D characteristic admittance. Ignore upstream state response
            // and 0D cross terms ONLY in this preconditioner, not in J*v.
            auto inverseDiagonal=[&](const Vector&){
                Vector d(m);for(std::size_t k=0;k<m;++k)
                    d[k]=a.ports[k].fluxState.dPressureDOutflow*flowScale[k]/pressureScale[k];
                return repeatScale(d);
            };
            auto solved=interfaceNewtonKrylov(packWaveform(guess),repeatScale(pressureScale),repeatScale(flowScale),residual,inverseDiagonal,tolerance,*krylov);
            n=std::move(solved.nonlinear);linearIterations=solved.linearIterations;
        }else n=interfaceNewton(packWaveform(guess),repeatScale(pressureScale),repeatScale(flowScale),residual,tolerance);
        const auto r=residual(n.x);finiteVector(r,2*m);
        auto p=unpackWaveform(n.x,m);
        if(one.time()!=t||zero.time()!=t||one.volume()!=a.volumeBefore||zero.volume()!=b.volumeBefore||!one.hasTrial()||!zero.hasTrial())
            throw std::logic_error("waveform trial mutated committed state");
        auto balance=[&](long double v){if(!std::isfinite(v)||std::abs(v)>volumeTolerance)throw std::runtime_error("waveform volume balance");};
        auto close=[](long double x,long double y,long double floor){return std::isfinite(x)&&std::isfinite(y)&&std::abs(x-y)<=floor+1e-8L*std::max(std::abs(x),std::abs(y));};
        long double va=0,vb=0,work=0;double moment=0.;
        for(std::size_t k=0;k<m;++k){
            if(std::abs(r[k]/flowScale[k])>tolerance||std::abs(r[m+k]/flowScale[k])>tolerance)throw std::runtime_error("replayed waveform residual");
            const auto& face=a.ports[k];const auto v0=b.portInwardVolume[k],m0=b.portInwardMoment[k];
            balance(static_cast<long double>(face.outwardVolume)-v0);
            balance(static_cast<long double>(face.outwardMoment)-m0);
            moment=std::max(moment,std::abs(face.outwardMoment-m0));
            if(!close(face.meanPressure,p.center[k],1e-6L))throw std::runtime_error("waveform mean pressure mismatch");
            const long double w1=static_cast<long double>(p.center[k])*face.outwardVolume+static_cast<long double>(p.amplitude[k])*face.outwardMoment;
            const long double w0=static_cast<long double>(p.center[k])*v0+static_cast<long double>(p.amplitude[k])*m0;
            if(!close(w1,face.outwardPressureWork,1e-12L)||!close(w0,b.portInwardPressureWork[k],1e-12L))
                throw std::runtime_error("waveform pressure work reconstruction mismatch");
            work+=std::abs(static_cast<long double>(face.outwardPressureWork)-b.portInwardPressureWork[k]);
            va+=face.outwardVolume;vb+=v0;
        }
        const long double ra=static_cast<long double>(a.volumeAfter)-a.volumeBefore+va;
        const long double rb=static_cast<long double>(b.volumeAfter)-b.volumeBefore-vb;
        const long double total=static_cast<long double>(a.volumeAfter)-a.volumeBefore+b.volumeAfter-b.volumeBefore;
        balance(ra);balance(rb);balance(total);balance(ra-a.volumeResidual);balance(rb-b.residual);
        if(!close(va,a.outwardVolume,1e-18L)||!close(vb,b.inwardVolume,1e-18L)||!std::isfinite(static_cast<double>(work)))
            throw std::runtime_error("waveform aggregate exchange mismatch");
        one.commitPrepared();zero.commitPrepared();
        return {{std::move(a),std::move(b),std::move(n),static_cast<double>(total),static_cast<double>(work)},std::move(p),moment,evaluations,linearIterations};
    }catch(...){one.rollback();zero.rollback();throw;}
}
template<class Distributed,class Lumped>
AdaptiveResult<WaveformCoupledStep> advanceWaveformClosedLoopAdaptive(Distributed& one,Lumped& zero,double requested,
    const PressureWaveform& guess,const Vector& pressureScale,const Vector& flowScale,RetryPolicy policy={},
    double cflFraction=.8,double tolerance=1e-9,double volumeTolerance=1e-12,std::size_t minimumSubsteps=4,const KrylovOptions* krylov=nullptr) {
    return retryStep(one.time(),requested,[&](double dt){
        auto scaled=guess;for(auto& a:scaled.amplitude)a*=dt/requested;
        return advanceWaveformClosedLoop(one,zero,dt,scaled,pressureScale,flowScale,cflFraction,tolerance,volumeTolerance,minimumSubsteps,krylov);
    },policy);
}
} // namespace eon::cardio1d
