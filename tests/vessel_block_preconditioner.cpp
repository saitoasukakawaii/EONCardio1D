#include "eoncardio1d/VesselBlockPreconditioner.hpp"
#include <iostream>
#include <iomanip>
using namespace eon::cardio1d;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
// Independently assemble the frozen Rusanov linear operator in physical
// coordinates. Use the physical flux differential, not block coefficients.
std::vector<double> applyReference(const CellResidualLayout& l,std::span<const FrozenVesselCell> cells,
                                   const std::vector<double>& d,double dt){
    auto rhs=d;std::size_t start=0;
    for(const auto& b:l.blocks()){
        using Pair=std::array<double,2>;
        std::vector<Pair> f(b.cells+1);
        const auto wave=[](FrozenVesselCell c){return std::abs(c.velocity)+c.waveSpeed;};
        for(std::size_t j=0;j<=b.cells;++j){
            const auto a=cells[start+(j?j-1:0)],z=cells[start+(j<b.cells?j:b.cells-1)];
            const Pair da=j?Pair{d[b.areaOffset+j-1],d[b.flowOffset+j-1]}:Pair{};
            const Pair dz=j<b.cells?Pair{d[b.areaOffset+j],d[b.flowOffset+j]}:Pair{};
            const double alpha=std::max(wave(a),wave(z));
            f[j][0]=.5*(da[1]+dz[1]-alpha*(dz[0]-da[0]));
            f[j][1]=.5*((a.waveSpeed*a.waveSpeed-a.velocity*a.velocity)*da[0]+2*a.velocity*da[1]
                +(z.waveSpeed*z.waveSpeed-z.velocity*z.velocity)*dz[0]+2*z.velocity*dz[1]-alpha*(dz[1]-da[1]));
        }
        for(std::size_t j=0;j<b.cells;++j){
            const auto c=cells[start+j];const auto ai=b.areaOffset+j,qi=b.flowOffset+j;
            rhs[ai]+=dt*(f[j+1][0]-f[j][0])/b.dx;
            rhs[qi]+=dt*((f[j+1][1]-f[j][1])/b.dx-c.friction*(d[qi]-c.velocity*d[ai])/c.area);
        }
        start+=b.cells;
    }
    return rhs;
}
double maxError(const std::vector<double>& a,const std::vector<double>& b){
    require(a.size()==b.size(),"size mismatch");double e=0.;
    for(std::size_t k=0;k<a.size();++k)e=std::max(e,std::abs(a[k]-b[k])/std::max({1e-12,std::abs(a[k]),std::abs(b[k])}));
    return e;
}
template<class F>void rejects(F f){bool ok=false;try{f();}catch(const std::exception&){ok=true;}require(ok,"bad preconditioner input accepted");}
}
int main()try{
    double error=0.,residual=0.;std::size_t cases=0;
    for(std::size_t n:{1u,2u,7u,64u,257u})for(double speed:{.03,1.,25.,300.})
      for(double dt:{1e-7,1e-4,.01,.5})for(int sign:{-1,0,1}){
        CellResidualLayout l({{"a",n,.007},{"b",3,.013},{"c",1,.021}});
        std::vector<FrozenVesselCell> cells;cells.reserve(l.size()/2);
        for(std::size_t j=0;j<l.size()/2;++j){
            const double c=speed*(1.+.23*std::sin(.21*j+.3));
            cells.push_back({2e-5*(1.+.17*std::cos(.7*j)),sign*.4*c*std::cos(.31*j),c,-.0001*(1.+.2*std::sin(.17*j))});
        }
        const auto pc=makeVesselBlockTridiagonal(l,cells,dt);
        for(int k=0;k<3;++k){
            std::vector<double> x(l.size());std::size_t start=0;
            for(const auto& b:l.blocks()){
                for(std::size_t j=0;j<b.cells;++j){
                    const double a=cells[start+j].area,c=cells[start+j].waveSpeed;
                    x[b.areaOffset+j]=a*(.8+.2*std::sin(.2*j+k));
                    x[b.flowOffset+j]=a*c*(.4+.3*std::cos(.3*j-k));
                }
                start+=b.cells;
            }
            const auto r=applyReference(l,cells,x,dt);const auto y=pc.apply(r);
            error=std::max(error,maxError(x,y));residual=std::max(residual,maxError(r,applyReference(l,cells,y,dt)));
            require(y==pc.apply(r),"repeated factor changed");++cases;
        }
    }
    CellResidualLayout l({{"a",1,.01}});std::vector<FrozenVesselCell> c{{1e-5,0.,1.,-1e-4}};
    rejects([&]{makeVesselBlockTridiagonal(l,c,0.);});
    rejects([&]{auto bad=c;bad[0].velocity=2.;makeVesselBlockTridiagonal(l,bad,.1);});
    rejects([&]{auto bad=c;bad[0].friction=1.;makeVesselBlockTridiagonal(l,bad,.1);});
    rejects([&]{auto bad=c;bad[0].area=0.;makeVesselBlockTridiagonal(l,bad,.1);});
    rejects([&]{makeVesselBlockTridiagonal(l,std::span<const FrozenVesselCell>{},.1);});
    const auto pc=makeVesselBlockTridiagonal(l,c,.1);
    rejects([&]{pc.apply(std::vector<double>{1.});});
    rejects([&]{pc.apply(std::vector<double>{0.,std::numeric_limits<double>::infinity()});});
    rejects([&]{const std::vector<VesselBlockRow> r(1);VesselBlockTridiagonal bad(l,r,std::array{1.});});
    rejects([&]{const std::array<VesselBlockRow,1> r{{{{1.,0.,0.,1.},{1.,0.,0.,1.},{}}}};VesselBlockTridiagonal bad(l,r,std::array{1.});});
    require(cases==720&&error<2e-8&&residual<2e-8,"vessel factor accuracy or coverage");
    std::cout<<std::setprecision(12)<<"vessel block cases="<<cases<<" invalid=9 max_relative_solution_error="<<error
        <<" max_relative_residual_error="<<residual<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
