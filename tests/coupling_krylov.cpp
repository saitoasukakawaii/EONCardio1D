#include "eoncardio1d/NewtonKrylov.hpp"
#include <iostream>
using namespace eon::cardio1d;
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main()try{
    // Non-symmetric 256-port, scaled nonlinear network surrogate. Sparse
    // nearest-neighbor interactions deliberately yield off-diagonal response.
    const std::size_t n=256;Vector target(n),scale(n),rs(n),inv(n);
    for(std::size_t i=0;i<n;++i){target[i]=.8+.2*std::sin(double(i));scale[i]=i%2?1e4:1e3;rs[i]=i%2?1e-5:1e-6;inv[i]=-1./(4.+.2*target[i]);}
    auto response=[&](const Vector& x){Vector z(n),r(n);for(std::size_t i=0;i<n;++i)z[i]=x[i]/scale[i];for(std::size_t i=0;i<n;++i){const double d=z[i]-target[i];r[i]=rs[i]*(-4*d-.1*(z[i]*z[i]-target[i]*target[i])+.25*(z[(i+n-1)%n]-target[(i+n-1)%n])-.15*(z[(i+1)%n]-target[(i+1)%n]));}return r;};
    auto root=interfaceNewtonKrylov(Vector(n,0.),scale,rs,response,[&](const Vector&){return inv;},1e-9);
    check(root.nonlinear.residual<1e-9&&root.evaluations<150,"matrix-free cost or residual");
    for(std::size_t i=0;i<n;++i)check(std::abs(root.nonlinear.x[i]/scale[i]-target[i])<1e-8,"matrix-free solution error");
    // True linear residual after a restart, not just Arnoldi's estimate.
    KrylovOptions options;options.restart=2;options.maxLinearIterations=100;options.relativeLinearTolerance=1e-10;
    auto linear=restartedGMRES(Vector{1.,2.,3.,4.},[](const Vector& x){return Vector{4*x[0]+x[1],3*x[1]+x[2],2*x[2]+.3*x[3],x[3]};},options);
    check(linear.iterations>2&&linear.residual<1e-10,"restarted GMRES");
    bool rejected=false;try{restartedGMRES(Vector{1.,2.},[](const Vector&){return Vector{0.,0.};});}catch(const std::runtime_error&){rejected=true;}check(rejected,"singular operator accepted");
    std::cout<<"256-port Newton-Krylov: residual="<<root.nonlinear.residual<<" evaluations="<<root.evaluations<<" linear_iterations="<<root.linearIterations<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
