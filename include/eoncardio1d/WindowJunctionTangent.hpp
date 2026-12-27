#pragma once
#include "JunctionAudit.hpp"
#include "Multiport.hpp"
#include "Port.hpp"
#include <string>

namespace eon::cardio1d {
// Frozen actual numerical-flux state of one face. Both flow directions
// point from the vessel into its internal junction, at either axial end.
struct JunctionLinearizationFace {
    JunctionFace state;
    double rho=0., resistance=0.;
    double interiorArea=0.,interiorOutflow=0.,interiorWaveSpeed=0.;
    std::string vessel;
    End end=End::inlet;
    // s=A*dI/dA for the actual discrete invariant; zero uses c for
    // continuum/arterial callers. Never use s in the pressure-law slope.
    double characteristicSlope=0.;
};
struct JunctionTangent {
    std::size_t node=0;
    std::vector<JunctionLinearizationFace> faces;
    Matrix area, outflow; // rows: faces; columns: outgoing characteristic w
    Vector commonHead;
    // Max dimensionless residual of the independently reconstructed local
    // mass, characteristic and total-head differential equations.
    double maxRelativeResidual=0.;
};

// Implicit derivative at a converged subcritical junction root. Use
// w=q/A+I(A), H=(P-Rq)/rho+0.5(q/A)^2, sum q=0,
// I'(A)=s/A (actual discrete quadrature slope) and P'(A)=rho*c^2/A.
// Eliminate each area and
// flow via one shared total-head direction. No nonlinear replay, FD,
// or dependence on the native root solver's iterative history.
inline JunctionTangent linearizeJunction(std::size_t node,
    std::vector<JunctionLinearizationFace> faces){
    if(faces.size()<2||faces.size()>4)throw std::invalid_argument("unsupported junction degree");
    const auto n=faces.size();
    std::vector<JunctionFace> primal;primal.reserve(n);
    for(const auto& f:faces)primal.push_back(f.state);
    auditJunction(primal);
    Vector u(n),k(n),b(n),a(n),g(n),s(n);
    double sum=0.;
    for(std::size_t i=0;i<n;++i){
        const auto& f=faces[i];const auto& z=f.state;
        if(!std::isfinite(f.rho)||f.rho<=0.||!std::isfinite(f.resistance)||f.resistance<0.||
           !std::isfinite(f.interiorArea)||f.interiorArea<=0.||
           !std::isfinite(f.interiorOutflow)||!std::isfinite(f.interiorWaveSpeed)||
           f.interiorWaveSpeed<=0.||std::abs(f.interiorOutflow/f.interiorArea)>=f.interiorWaveSpeed)
            throw std::runtime_error("invalid junction tangent material/interior state");
        u[i]=z.outflow/z.area;
        if(z.waveSpeed-std::abs(u[i])<=1e-8*z.waveSpeed)
            throw std::runtime_error("junction tangent too near sonic branch");
        s[i]=f.characteristicSlope==0.?z.waveSpeed:f.characteristicSlope;
        const double r=f.resistance/f.rho,c=z.waveSpeed,velocity=u[i];
        if(!std::isfinite(s[i])||s[i]<=0.||s[i]-velocity<=1e-8*s[i])
            throw std::runtime_error("junction discrete characteristic near singular");
        b[i]=velocity-r*z.area;
        // At fixed w: dQ=(u-s)dA. dH/dA then includes the
        // difference between the pressure-law and invariant slopes.
        // Preserve the factored arterial expression in its exact case.
        a[i]=s[i]==c?(c-velocity)*(c+r*z.area)/z.area:
            (c*c-velocity*s[i])/z.area+r*(s[i]-velocity);
        k[i]=(s[i]-velocity)/a[i];
        g[i]=(c-velocity)*(c+velocity)/a[i];
        if(!std::isfinite(k[i])||k[i]<=0.||!std::isfinite(a[i])||a[i]<=0.||
           !std::isfinite(b[i])||!std::isfinite(g[i])||g[i]<=0.)
            throw std::runtime_error("invalid junction tangent coefficients");
        sum+=k[i];
    }
    if(!std::isfinite(sum)||sum<=0.)throw std::runtime_error("singular junction head response");
    JunctionTangent result;result.node=node;
    result.area.assign(n,Vector(n));result.outflow.assign(n,Vector(n));result.commonHead.resize(n);
    const auto eps=256.*std::numeric_limits<double>::epsilon();
    auto residual=[&](double error,double scale){
        if(!std::isfinite(error)||!std::isfinite(scale)||scale<0.)
            throw std::runtime_error("nonfinite junction tangent residual");
        const double norm=std::abs(error)/std::max(scale,std::numeric_limits<double>::min());
        if(!std::isfinite(norm)||norm>eps)throw std::runtime_error("inconsistent junction tangent");
        result.maxRelativeResidual=std::max(result.maxRelativeResidual,norm);
    };
    for(std::size_t j=0;j<n;++j){
        const double dh=g[j]/sum;result.commonHead[j]=dh;
        double mass=0.,scale=0.;
        for(std::size_t i=0;i<n;++i){
            const auto& f=faces[i];const auto& z=f.state;
            const double dw=i==j?1.:0.;
            const double dA=(dh-b[i]*dw)/a[i];
            const double dQ=g[i]*dw-k[i]*dh;
            result.area[i][j]=dA;result.outflow[i][j]=dQ;
            if(!std::isfinite(dA)||!std::isfinite(dQ)||!std::isfinite(dh))
                throw std::runtime_error("nonfinite junction response");
            mass+=dQ;scale+=std::abs(dQ);
            // Reconstruct the uneliminated equations using the original
            // variables, not the scalar Schur elimination above.
            const double wa=(s[i]-u[i])/z.area*dA,wq=dQ/z.area;
            residual(wa+wq-dw,std::abs(wa)+std::abs(wq)+std::abs(dw));
            const double ha=(z.waveSpeed*z.waveSpeed-u[i]*u[i])/z.area*dA;
            const double hq=(u[i]/z.area-f.resistance/f.rho)*dQ;
            residual(ha+hq-dh,std::abs(ha)+std::abs(hq)+std::abs(dh));
        }
        residual(mass,scale);
    }
    result.faces=std::move(faces);return result;
}
} // namespace eon::cardio1d
