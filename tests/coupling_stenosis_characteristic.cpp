#include "eoncardio1d/StenosisCoupling.hpp"
#include <array>
#include <iostream>
#include <iomanip>
#include <limits>
using namespace eon::cardio1d;
namespace {
constexpr double rho=1060.;
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void close(double actual,double expected,double atol,double rtol,const char* why){
    if(!std::isfinite(actual)||!std::isfinite(expected)||std::abs(actual-expected)>atol+rtol*std::abs(expected)){
        std::cerr<<std::setprecision(17)<<why<<": actual="<<actual<<" expected="<<expected<<'\n';
        throw std::runtime_error(why);
    }
}
template<class E,class F>void rejects(F f,const char* why){bool failed=false;try{f();}catch(const E&){failed=true;}check(failed,why);}
// Independent head and energy oracle, from the returned face states.
void audit(const StenosisSample& s,const StenosisLaw& law,double qold,double dt){
    const double q=s.upstream.outflow;
    check(q==s.flow&&s.downstream.outflow==-q&&s.previousFlow==qold&&s.dt==dt,"exact signed flow/history");
    const double head=s.upstream.pressure+.5*rho*std::pow(q/s.upstream.area,2)
                    -s.downstream.pressure-.5*rho*std::pow(q/s.downstream.area,2);
    const double loss=law.linear*q+law.quadratic*std::copysign(q*q,q)+law.inertial*(q-qold)/dt;
    close(head,loss,2e-7,2e-10,"independent total pressure loss");
    const double dissipated=dt*(law.linear*q*q+law.quadratic*std::pow(std::abs(q),3));
    const double energy=.5*law.inertial*(q*q-qold*qold);
    const double defect=.5*law.inertial*std::pow(q-qold,2);
    close(s.dissipatedWork,dissipated,1e-23,1e-12,"resistive dissipation");
    close(s.storageChange,energy,1e-23,1e-12,"inertial energy change");
    close(s.backwardEulerDefect,defect,1e-23,1e-12,"BE energy defect");
    close(dt*q*head,dissipated+energy+defect,1e-18,1e-7,"independent discrete work balance");
    check(s.dissipatedWork>=0.&&s.backwardEulerDefect>=0.&&s.residualDerivative<0.,"passivity and monotone tangent");
}
constexpr double a=3e-5,b=2e-5,c=4.,d=6.;
constexpr double za=rho*c/a,zb=rho*d/b;
PortSample affine(double h,double q,double area,double speed){
    const double z=rho*speed/area;
    return {area,h-z*q-.5*rho*std::pow(q/area,2),q,speed,-z};
}
void analytic(){
    int cases=0;
    for(auto law:{StenosisLaw{0.,0.,0.},StenosisLaw{1e7,0.,2e5},StenosisLaw{3e7,8e12,0.},StenosisLaw{3e7,8e12,2e5}})
      for(double dt:{1e-5,1e-3,.1})for(double prev:{-2e-6,0.,2e-6})for(double delta:{-500.,-30.,0.,30.,500.}){
        const auto s=solveStenosisCharacteristic(law,rho,prev,dt,
            [&](double q){return affine(10000.+delta,q,a,c);},[&](double q){return affine(10000.,q,b,d);});
        const double B=za+zb+law.linear+law.inertial/dt, D=delta+(law.inertial/dt)*prev;
        // Stable closed form, also valid for zero quadratic coefficient.
        const double q=2*D/(B+std::sqrt(B*B+4*law.quadratic*std::abs(D)));
        close(s.flow,q,5e-16,2e-9,"signed analytic flow");
        close(s.residualDerivative,-(B+2*law.quadratic*std::abs(q)),1e-3,2e-9,"analytic tangent");
        audit(s,law,prev,dt);++cases;
    }
    std::cout<<"affine characteristic cases="<<cases<<'\n';
}
struct Tube {
    double area0,beta,base,w;
    double speed(double A)const{return std::sqrt(beta*std::sqrt(A/area0)/(2*rho));}
    double invariant(double A)const{return 4*(speed(A)-speed(area0));}
    double pressure(double A)const{return base+beta*(std::sqrt(A/area0)-1.);}
    PortSample face(End end,double q)const{
        return solvePort(end,Control::outflow,q,area0,axialSign(end)*area0*w,rho,
            [&](double A){return invariant(A);},[&](double A){return speed(A);},[&](double A){return pressure(A);},
            [&](double p){return area0*std::pow(1+(p-base)/beta,2);});
    }
};
void nonlinear(){
    int cases=0;double maxFlow=0.,maxDerivative=0.;
    const StenosisLaw law{2e7,8e12,1e5};
    for(double q:{-5e-6,-2e-6,0.,2e-6,5e-6})for(double prev:{-1e-6,0.,1e-6})for(double dt:{2e-4,.01}){
        Tube up{3e-5,6e4,10000.,0.},down{2e-5,1e5,10000.,0.};
        const double au=.9*up.area0,ad=1.1*down.area0;
        up.w=q/au+up.invariant(au);down.w=-q/ad+down.invariant(ad);
        const double drop=law.linear*q+law.quadratic*std::copysign(q*q,q)+law.inertial*(q-prev)/dt;
        up.base+=drop-(up.pressure(au)-down.pressure(ad)+.5*rho*(std::pow(q/au,2)-std::pow(q/ad,2)));
        auto u=[&](double Q){return up.face(End::outlet,Q);};
        auto v=[&](double Q){return down.face(End::inlet,Q);};
        const auto s=solveStenosisCharacteristic(law,rho,prev,dt,u,v);
        close(s.flow,q,1e-14,2e-9,"nonlinear manufactured flow");
        close(s.upstream.area,au,1e-15,1e-9,"upstream area");
        close(s.downstream.area,ad,1e-15,1e-9,"downstream area");
        close(s.flow/s.upstream.area+up.invariant(s.upstream.area),up.w,1e-10,1e-10,"upstream invariant");
        close(-s.flow/s.downstream.area+down.invariant(s.downstream.area),down.w,1e-10,1e-10,"downstream invariant");
        audit(s,law,prev,dt);
        auto residual=[&](double Q){auto x=u(Q),y=v(-Q);return x.pressure-y.pressure+.5*rho*(std::pow(Q/x.area,2)-std::pow(Q/y.area,2))-
                law.linear*Q-law.quadratic*Q*std::abs(Q)-law.inertial*(Q-prev)/dt;};
        // Richardson removes the O(eps) term at the Q*abs(Q) kink in the second derivative.
        auto fd=[&](double h){return (residual(s.flow+h)-residual(s.flow-h))/(2*h);};
        const double derivative=2*fd(5e-10)-fd(1e-9);
        close(derivative,s.residualDerivative,1e-2,3e-7,"nonlinear finite-difference tangent");
        maxFlow=std::max(maxFlow,std::abs(q-s.flow));maxDerivative=std::max(maxDerivative,std::abs(derivative/s.residualDerivative-1.));++cases;
    }
    std::cout<<std::setprecision(12)<<"nonlinear Port.hpp cases="<<cases<<" max_flow_error="<<maxFlow<<" max_relative_tangent_error="<<maxDerivative<<'\n';
}
void invalid(){
    auto u=[](double q){return affine(10000.,q,a,c);};auto v=[](double q){return affine(10000.,q,b,d);};
    const StenosisLaw law{2e7,8e12,1e5};const double nan=std::numeric_limits<double>::quiet_NaN();
    for(auto bad:{StenosisLaw{-1.,0.,0.},StenosisLaw{0.,nan,0.},StenosisLaw{0.,0.,-1.}})
        rejects<std::invalid_argument>([&]{solveStenosisCharacteristic(bad,rho,0.,.001,u,v);},"invalid coefficient accepted");
    for(double dt:{0.,-1.,nan,std::numeric_limits<double>::denorm_min()})
        rejects<std::invalid_argument>([&]{solveStenosisCharacteristic(law,rho,0.,dt,u,v);},"invalid dt accepted");
    rejects<std::invalid_argument>([&]{solveStenosisCharacteristic(law,0.,0.,.001,u,v);},"invalid density accepted");
    rejects<std::invalid_argument>([&]{solveStenosisCharacteristic(law,rho,nan,.001,u,v);},"invalid history accepted");
    rejects<std::runtime_error>([&]{solveStenosisCharacteristic(law,rho,0.,.001,[&](double q){auto f=u(q);f.outflow=q+1e-8;return f;},v);},"incompatible face accepted");
    rejects<std::runtime_error>([&]{solveStenosisCharacteristic(law,rho,0.,.001,[&](double q){auto f=u(q);f.area=0.;return f;},v);},"nonpositive face accepted");
    rejects<std::runtime_error>([&]{solveStenosisCharacteristic({0.,0.,0.},rho,0.,.001,[](double q){return affine(1e9,q,a,c);},v);},"infeasible supercritical root accepted");
    // The previous flow is outside the current admissible range but the
    // physical root is not. History guesses are optional, never clamped.
    const auto s=solveStenosisCharacteristic({1e7,0.,0.},rho,1.,.001,u,v);
    check(s.flow==0.,"inadmissible history guess poisoned root");
    std::cout<<"12 invalid inputs rejected; inadmissible history guess recovered\n";
}
}
int main()try{analytic();nonlinear();invalid();return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
