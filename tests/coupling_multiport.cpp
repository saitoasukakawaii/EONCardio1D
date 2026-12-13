#include "eoncardio1d/Multiport.hpp"
#include <iostream>
using namespace eon::cardio1d;
void require(bool ok,const char* msg) {if(!ok) throw std::runtime_error(msg);}
int main() try {
    // Independent cross-coupled affine benchmark, SI pressure and flow.
    const Vector x{2e-6,-3e-6}, xs{1e-6,1e-6}, ps{1e4,1e4};
    auto response=[](const Vector& q){return Vector{1e4-2e9*q[0]+0.5e9*q[1],9e3+0.7e9*q[0]-3e9*q[1]};};
    auto J=responseJacobian(x,xs,response);
    const Matrix expected{{-2e9,0.5e9},{0.7e9,-3e9}};
    for(std::size_t i=0;i<2;++i) for(std::size_t j=0;j<2;++j)
        require(std::abs(J[i][j]/expected[i][j]-1)<1e-8,"off-diagonal derivative");
    const auto p=response(x);
    auto residual=[&](const Vector& q){auto r=response(q);for(int i=0;i<2;++i)r[i]-=p[i];return r;};
    auto result=interfaceNewton(Vector{0,0},xs,ps,residual,1e-10);
    require(std::abs(result.x[0]-x[0])<1e-14 && std::abs(result.x[1]-x[1])<1e-14,"scaled Newton root");
    auto nonlinear=[](const Vector& q){return Vector{q[0]*q[0]+q[1]-5,q[0]+q[1]*q[1]-5};};
    auto root=interfaceNewton(Vector{1,1},Vector{1,1},Vector{1,1},nonlinear,1e-10);
    require(root.residual<1e-10,"nonlinear convergence");
    bool failed=false;try{solveDense({{1,2},{2,4}},{1,2});}catch(const std::runtime_error&){failed=true;}
    require(failed,"singular rejection");
    // A feasible boundary root requires an inward one-sided stencil.
    auto halfspace=[](const Vector& q) {
        if(q[0]<0.) throw std::runtime_error("outside admissible domain");
        return Vector{3.*q[0]+2.*q[1]-1.,q[0]+4.*q[1]-2.};
    };
    const auto H=responseJacobian(Vector{0.,0.},Vector{1.,1.},halfspace);
    require(std::abs(H[0][0]-3.)<1e-8 && std::abs(H[1][0]-1.)<1e-8,"one-sided feasible derivative");
    auto hroot=interfaceNewton(Vector{0.,0.},Vector{1.,1.},Vector{1.,1.},halfspace,1e-10);
    require(std::abs(hroot.x[0])<1e-9 && std::abs(hroot.x[1]-0.5)<1e-9,"halfspace root");
    bool invalid=false;
    try {responseJacobian(Vector{0.},Vector{1.},[](const Vector& q) {
        if(q[0]!=0.) throw std::invalid_argument("invalid configuration");return Vector{0.};
    });} catch(const std::invalid_argument&) {invalid=true;}
    require(invalid,"configuration errors are not perturbation failures");
    std::cout<<"multiport checks passed\n"; return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
