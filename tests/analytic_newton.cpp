#include "eoncardio1d/AnalyticNewton.hpp"
#include "eoncardio1d/ImplicitBlocks.hpp"
#include <iostream>
using namespace eon::cardio1d;
void require(bool x,const char* s){if(!x)throw std::runtime_error(s);}
int main()try{
    KrylovOptions o;o.relativeLinearTolerance=1e-10;
    const Vector x{.9,1.9},scale{1.,1.};
    const auto result=analyticNewtonKrylov(x,scale,scale,
        [](const Vector& z){return Vector{z[0]*z[0]+z[1]-3.,z[0]+z[1]*z[1]-5.};},
        [](const Vector& z,const Vector& d){return Vector{2*z[0]*d[0]+d[1],d[0]+2*z[1]*d[1]};},
        [](const Vector& z)->PhysicalInverse{return [z](const Vector& r){return Vector{r[0]/(2*z[0]),r[1]/(2*z[1])};};},
        [](const Vector& z){return z[0]>0.&&z[1]>0.;},1e-12,o);
    require(std::abs(result.nonlinear.x[0]-1.)<1e-10&&std::abs(result.nonlinear.x[1]-2.)<1e-10,"analytic Newton root");
    require(result.jvpEvaluations>0&&result.linearIterations>0,"analytic GMRES not exercised");
    const CellResidualLayout layout({{"tube",2,.01}});
    const CellBlockJacobi p(layout,{{0,2,2.,-3.,4.},{1,3,5.,6.,7.}});
    const auto b=p.apply(Vector{2.,10.,1.,20.});
    require(b==Vector{1.,2.,1.,8./7.},"cell block inverse");
    bool rejected=false;try{CellBlockJacobi bad(layout,{{0,2,0.,0.,1.},{1,3,1.,0.,1.}});}catch(const std::invalid_argument&){rejected=true;}
    require(rejected,"singular block accepted");
    std::cout<<"analytic Newton iterations="<<result.nonlinear.iterations<<" JVP="<<result.jvpEvaluations
        <<" residual="<<result.nonlinear.residual<<" block inverse PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
