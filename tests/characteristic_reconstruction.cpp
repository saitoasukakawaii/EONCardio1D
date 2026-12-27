#include "eoncardio1d/CharacteristicReconstruction.hpp"
#include "eoncardio1d/CoupledNetwork.hpp"
#include "eoncardio1d/ReconstructionTangent.hpp"
#include <yaml-cpp/yaml.h>

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eon::cardio1d;
namespace ch = eon::cardio1d::characteristic;

void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}
template<class Function> void rejects(Function&& run) {
    try { run(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("unsupported configuration or operator accepted");
}

void polynomial() {
    // Integrate each monomial exactly. The reference does not use the
    // primitive-interpolation coefficients of the implementation.
    for (int k=0; k<=4; ++k) {
        const auto mean = [k](double x, double width) {
            return width == 0. ? std::pow(x,k) :
                (std::pow(x+width*.5,k+1)-std::pow(x-width*.5,k+1))/(width*(k+1));
        };
        const auto d = [&](int j) { return mean(j,1.)-mean(j-1,1.); };
        for (double sign : {-1.,1.}) for (double nu : {0.,.125,.5,.625,.875,1.}) {
            const double s = ch::sweptIncrement(d(-1),d(0),d(1),d(2),sign*(.5-nu));
            const double center = sign*.5*(1.-nu);
            require(std::abs(mean(0.,1.)+center*s-mean(center,nu))<2.e-14,"swept monomial average");
        }
    }
    // A smooth quadratic pulse need not have zero slope in the cell
    // containing its true maximum. A change of concavity must stop release.
    require(std::abs(ch::limitedIncrement(3.5,1.5,-.5,-2.5,0.)-.5)<1.e-15,"clipped extremum");
    require(ch::limitedIncrement(-1.,1.5,-.5,-2.5,0.)==0.,"inconsistent curvature");
    require(ch::limitedIncrement(1.,1.,0.,0.,-.5)==0.,"flat shoulder");
    for (std::size_t n=1; n<=7; ++n) for (std::size_t i=0; i<n; ++i) {
        auto diff = [n](std::size_t j) {
            require(j>0 && j<n,"out of bounds near vessel end");
            return 3.;
        };
        require(ch::increment(i,n,-.35,diff)==(n<3?0.:3.),"short vessel slope");
    }
}

void directions() {
    using J=spatial_detail::Jet;
    // Nonzero step derivative, nonuniform field, both characteristics. Test
    // the swept-interval dependence separately from the Hancock flux step.
    const std::array x{-.8,-.4,-.15,.09,.3,.44,.49,.42,.29};
    const std::array q{.24,.11,-.12,.05,.13,.17,.19,.11,-.02};
    const auto field=[&](std::size_t i){return J(x[i],.04*std::sin(i+.2));};
    const auto flow=[&](std::size_t i){return J(q[i],.03*std::cos(i+.3));};
    constexpr double dx=.03, h=2.e-5;
    double worst=0.;
    for(std::size_t i=0; i<x.size(); ++i) {
        const auto tangent=ch::differentiate(i,x.size(),dx,J(.2,-.1),J(2.,.05),
                                              J(.3,.04),J(.23,.1),field,flow,false);
        require(tangent.smooth && tangent.unique,"nonzero-step fixture at a kink");
        auto perturbed=[&](double t) {
            auto at=[&](J value){return value.v+t*value.d;};
            return ch::project(i,x.size(),.2-.1*t,2.+.05*t,.3+.04*t,.23+.1*t,
                [&](std::size_t j){return ch::Increments<double>{
                    at(field(j))-at(field(j-1)),at(flow(j))-at(flow(j-1))};});
        };
        const auto plus=perturbed(h), minus=perturbed(-h);
        worst=std::max({worst,std::abs(tangent.field.d-(plus.field-minus.field)/(2*h*dx)),
                        std::abs(tangent.flow.d-(plus.flow-minus.flow)/(2*h*dx))});
    }
    std::cout<<"nonzero-step gradient max abs error="<<worst<<'\n';
    require(worst<1.e-8,"derivative of the swept interval");

    // At a plateau the actual forward directional derivative is nonlinear.
    // A Newton operator must use one fixed selection across all directions.
    const auto active=[&](double direction, bool freeze) {
        return ch::differentiate(0,3,1.,J(0.),J(1.),J(1.),J(.42),
            [](std::size_t){return J(0.);},
            [=](std::size_t k){return J(k==0?0.:1.,k==2?direction:0.);},freeze);
    };
    const auto a=active(1.,false), b=active(-1.,false);
    require(!a.smooth && !a.unique && a.flow.d==2. && b.flow.d==0.,"one-sided endpoint derivative");
    const auto pos=active(1.,true), neg=active(-1.,true);
    require(!pos.smooth && pos.flow.d==-neg.flow.d,"frozen endpoint derivative");

    std::array<FaceDirection,5> cells{};
    std::array<FaceMaterial,5> material{};
    std::array<FaceMaterial,6> faces{};
    std::array<ReconstructedCellDirection,5> result{};
    for(std::size_t i=0; i<5; ++i)cells[i]={1.,0.,0.,double(i)};
    material.fill({1.,2.,1.});
    faces.fill(material.front());
    for(bool freeze:{false,true}) {
        reconstructCellDirections(cells,material,faces,1.,ReconstructionKind::characteristic_csl,
                                  false,result,freeze);
        const auto& r=result[2];
        require(!r.smooth && r.krylovLinear==freeze && r.directional!=freeze,"plateau flags");
        require(r.flowGradient.derivative==(freeze?0.:1.),"plateau gradient");
    }
}

void squareWave() {
    // Conservative periodic upwind step with the actual limited slope.
    // A smooth-extremum limiter is not strictly TVD. Measure the excursion.
    constexpr std::size_t n=100;
    double excursion=0., excessVariation=0.;
    for (double nu : {.1,.2,.5,.64,.8,.98}) {
        std::array<double,n> v{}, face{};
        for (std::size_t j=40; j<60; ++j) v[j]=1.;
        for (int t=0; t<std::lround(n/nu); ++t) {
            auto d = [&](std::size_t j) {return v[j%n]-v[(j+n-1)%n];};
            for (std::size_t i=0; i<n; ++i)
                face[i]=v[i]+.5*(1.-nu)*ch::limitedIncrement(d(i+n-1),d(i),d(i+1),d(i+2),.5-nu);
            for (std::size_t i=0; i<n; ++i) v[i]-=nu*(face[i]-face[(i+n-1)%n]);
            double tv=0., mass=0.;
            for (std::size_t i=0; i<n; ++i) {
                excursion=std::max({excursion,-v[i],v[i]-1.});
                tv+=std::abs(d(i));
                mass+=v[i];
            }
            excessVariation=std::max(excessVariation,tv-2.);
            require(std::abs(mass-20.)<1.e-11,"scalar mass drift");
        }
    }
    std::cout<<"scalar excursion="<<excursion<<" excess TV="<<excessVariation<<'\n';
    require(excursion<1.e-5 && excessVariation<1.e-4,"excess scalar ringing");
}

YAML::Node config() {
    return YAML::Load(R"(
blood: {rho: 1050, mu: 0.004, sigma: 0.5}
solver: {Period: 1, Ccfl: 0.8}
network:
- {label: taper, sn: 1, tn: 2, L: 0.16, M: 63, Rp: 0.01, Rd: 0.006, E: 400000, h0: 0.0015,
   Pd: 0, Pinit: 1300, Pext: 0, inlet: external, outletType: external,
   wellBalancedArtery: true, reconstruction: characteristic_csl}
)");
}

void venousSpeedCheck() {
    // A moderate venous trace can travel faster than the unrelated
    // arterial square-root formula evaluated with the same numeric K.
    auto cfg=config();
    auto v=cfg["network"][0];
    v.remove("Rp");v.remove("Rd");v.remove("E");v.remove("wellBalancedArtery");
    v["vesselType"]="vein";v["R0"]=.01;v["K"]=40.;v["Pinit"]=300.;
    CoupledNetwork net(cfg);
    const std::array commands{PortCommand{1,Control::pressure,1400.},PortCommand{2,Control::pressure,300.}};
    bool crossed=false;
    for(int j=0;j<10;++j) {
        const auto step=net.trialStep(.25*net.maxDt(),commands);
        require(std::abs(step.volumeResidual)<1.e-16,"venous wave mass");
        net.commit();
        const auto field=net.committedFields().front();
        const double a=field.area.front(),u=field.flow.front()/a;
        const double r=a/(std::acos(-1.)*1.e-4);
        const double c=std::sqrt(40.*(10.*std::pow(r,10.)+1.5*std::pow(r,-1.5))/1050.);
        require(std::abs(u)<c,"venous wave left subcritical branch");
        crossed|=u>std::sqrt(20.*std::sqrt(r)/1050.);
    }
    require(crossed,"venous fixture did not distinguish wall laws");
}

void equilibrium(bool vein=false) {
    auto cfg=config();
    const double pressure=vein?-50.:1300.;
    if(vein){
        auto v=cfg["network"][0];
        v["vesselType"]="vein";v.remove("wellBalancedArtery");
        v["E"]=70000.;v["Pinit"]=pressure;
    }
    CoupledNetwork net(cfg);
    const std::array cmd{PortCommand{1,Control::pressure,pressure},PortCommand{2,Control::pressure,pressure}};
    require(net.supportsLocalTime(),"elastic local tracing unavailable");
    auto observer=net.makeCellResidualEvaluator();
    const auto x=net.committedCellState();
    const auto ends=observer->sampleVesselEnds(x,cmd);
    require(ends.size()==1 && std::abs(ends[0].inlet.axialFlow)<1.e-14 &&
            std::abs(ends[0].outlet.axialFlow)<1.e-14,"instantaneous resting ends");
    const auto before=net.checkpointCommitted();
    net.trialLocalWindow(.5*net.maxDt(),cmd);
    net.rollback();
    require(net.checkpointCommitted()==before,"local rollback failed");
    const std::array pulse{PortCommand{1,Control::pressure,pressure+(vein?1.:50.)},cmd[1]};
    net.trialStep(.5*net.maxDt(),pulse);
    net.rollback();
    require(net.checkpointCommitted()==before,"changed committed state after rollback");
    for (int j=0; j<200; ++j) {
        const auto step=net.trialStep(.8*net.maxDt(),cmd);
        require(std::abs(step.volumeResidual)<1.e-16,"step mass drift");
        net.commit();
    }
    const auto y=net.committedCellState();
    double area=0.,flow=0.;
    for (std::size_t i=0; i<x.size()/2; ++i) {
        area=std::max(area,std::abs(x[i]-y[i])/x[i]);
        flow=std::max(flow,std::abs(y[i+x.size()/2]));
    }
    std::cout<<"taper relative A change="<<area<<" Q="<<flow<<'\n';
    require(area<1.e-11 && flow<1.e-14,"taper at rest moved");
    rejects([]{auto cfg=config(); cfg["network"][0]["viscoelastic"]=true; CoupledNetwork bad(cfg);});
    rejects([]{auto cfg=config(); cfg["network"][0]["reconstruction"]="bad"; CoupledNetwork bad(cfg);});
}
} // namespace

int main() try {
    polynomial();
    directions();
    squareWave();
    equilibrium();
    equilibrium(true);
    venousSpeedCheck();
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
