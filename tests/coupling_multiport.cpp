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
    // All updates occur in dimensionless coordinates. Coupled rows and
    // unequal column scales make a transpose or missing scale observable.
    Matrix scaled;
    InterfaceSolveStats stats;
    const Vector xx{4e-6,1e-6},pp{3e3,2e4};
    auto affine=interfaceBroyden(Vector{0,0},xx,pp,residual,scaled,1e-10,20,&stats);
    require(affine.residual<=1e-10 && stats.jacobians==1 && !stats.reused &&
            stats.evaluations==6+affine.iterations,"cold scaled secant");
    for(std::size_t i=0;i<2;++i) for(std::size_t j=0;j<2;++j)
        require(std::abs(scaled[i][j]*pp[i]/xx[j]/expected[i][j]-1)<1e-8,"scaled secant matrix");
    // New residual at the next window; no cross-window residual pairs.
    auto shifted=[&](const Vector& q){auto r=residual(q);r[0]-=100.;r[1]+=10.;return r;};
    auto warm=interfaceBroyden(affine.x,xx,pp,shifted,scaled,1e-10,20,&stats);
    require(stats.reused && !stats.jacobians && stats.evaluations==1+warm.iterations &&
            warm.x!=affine.x && warm.residual<=1e-10,"warm scaled secant");
    auto exact=interfaceBroyden(warm.x,xx,pp,shifted,scaled,1e-10,20,&stats);
    require(!exact.iterations && stats.evaluations==1 && !stats.reused,"accepted initial guess");
    scaled={{1.,2.},{2.,4.}};
    auto recovered=interfaceBroyden(Vector{1,1},Vector{1,1},Vector{1,1},nonlinear,scaled,1e-10,20,&stats);
    require(recovered.residual<=1e-10 && stats.reused && stats.jacobians==1,"singular seed recovery");
    Matrix wrong{{-1.}};
    const auto line=[](const Vector& y){return Vector{y[0]-1.};};
    auto reroot=interfaceBroyden(Vector{0},Vector{1},Vector{1},line,wrong,1e-10,20,&stats);
    require(stats.backtracks==24 && stats.jacobians==1 && std::abs(reroot.x[0]-1)<1e-10,
            "reject stale uphill direction and refresh");
    Matrix damped{{.3}};
    auto quadratic=[](const Vector& y){return Vector{y[0]*y[0]-2.};};
    auto first=interfaceBroyden(Vector{1},Vector{1},Vector{1},quadratic,damped,.1,1,&stats);
    require(stats.backtracks==3 && std::abs(damped[0][0]-(first.x[0]+1.))<1e-12,
            "accepted damped secant");
    const auto before=damped;
    failed=false;
    try{interfaceBroyden(Vector{1},Vector{1},Vector{1},quadratic,damped,1e-14,1,&stats);}
    catch(const std::runtime_error&){failed=true;}
    require(failed && damped==before && stats.backtracks==3,"failed solve leaked history");
    failed=false;
    try{interfaceBroyden(Vector{1},Vector{1},Vector{1},[](const Vector&){return Vector{NAN};},damped);}
    catch(const std::runtime_error&){failed=true;}
    require(failed && damped==before,"non-finite initial response was accepted");
    failed=false;
    try{interfaceBroyden(Vector{1},Vector{1},Vector{1},[](const Vector&){return Vector{1.,2.};},damped);}
    catch(const std::logic_error&){failed=true;}
    require(failed && damped==before,"wrong response dimension");
    failed=false;
    int calls=0;
    try{interfaceNewton(Vector{1},Vector{1},Vector{1},[&](const Vector&){
        return ++calls==1?Vector{1.}:Vector{};
    });} catch(const std::logic_error&){failed=true;}
    require(failed && calls==2,"Jacobian accepted resized response");
    scaled.clear();
    auto bounded=interfaceBroyden(Vector{0.,0.},Vector{1.,1.},Vector{1.,1.},halfspace,scaled,1e-10,20,&stats);
    require(bounded.residual<=1e-10 && std::abs(bounded.x[1]-.5)<1e-9,"one-sided Broyden root");
    std::cout<<"multiport checks passed\n"; return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
