#include "eoncardio1d/ReconstructionTangent.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace eon::cardio1d;
namespace {
void check(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
struct Stats{int smooth=0,ties=0,guards=0,networks=0,invalid=0;double primal=0.,direction=0.;};
void compare(double x,double y,double scale,double tol,double& worst,const char* why){
    const double error=std::abs(x-y)/std::max({scale,std::abs(x),std::abs(y)});
    if(!std::isfinite(error)||error>tol){std::cerr<<why<<" got="<<x<<" expected="<<y<<" error="<<error<<'\n';throw std::runtime_error(why);}
    worst=std::max(worst,error);
}
using Three=std::array<double,3>;
Three nativeSlopes(double l,double r,double dx,ReconstructionKind kind){
    if(kind==ReconstructionKind::mc){double s=mcIncrement(l,r)/dx;return {s,s,s};}
    const double ratio=std::abs(r)<1e-22?(l>0.?double(INT_MAX):-double(INT_MAX)):l/r;
    const double phi=superbee(ratio);
    return {.5*phi*((1.+kappaMUSCL)*l+(1.-kappaMUSCL)*r)/dx,
            .5*phi*((1.-kappaMUSCL)*l+(1.+kappaMUSCL)*r)/dx,.5*phi*(l+r)/dx};
}
Three values(LimitedSlopeDirection s){return {s.left.value,s.right.value,s.center.value};}
Three directions(LimitedSlopeDirection s){return {s.left.derivative,s.right.derivative,s.center.derivative};}
void limiters(Stats& stats){
    for(auto kind:{ReconstructionKind::legacy,ReconstructionKind::mc})
      for(double ratio:{-2.,-.15,.2,.7,1.4,2.6,4.})for(double sign:{-1.,1.})for(double scale:{1e-8,1.,1e3}){
        const ScalarDirection l{sign*ratio*scale,.19*scale},r{sign*scale,-.13*scale};
        const auto s=limitedSlopeDirection(l,r,.02,kind);check(s.smooth&&s.directional,"smooth limiter rejected");
        const auto v=values(s),d=directions(s),ref=nativeSlopes(l.value,r.value,.02,kind);
        constexpr double h=1e-5;
        const auto p=nativeSlopes(l.value+h*l.derivative,r.value+h*r.derivative,.02,kind);
        const auto n=nativeSlopes(l.value-h*l.derivative,r.value-h*r.derivative,.02,kind);
        for(int j=0;j<3;++j){compare(v[j],ref[j],scale/.02,1e-14,stats.primal,"limiter value");
            compare(d[j],(p[j]-n[j])/(2*h),scale/.02,2e-9,stats.direction,"limiter smooth direction");}
        const auto extra=directions(limitedSlopeDirection({l.value,-.11*scale},{r.value,.23*scale},.02,kind));
        const auto sum=directions(limitedSlopeDirection({l.value,.08*scale},{r.value,.10*scale},.02,kind));
        const auto multiple=directions(limitedSlopeDirection({l.value,-2.*l.derivative},{r.value,-2.*r.derivative},.02,kind));
        for(int j=0;j<3;++j){compare(sum[j],d[j]+extra[j],scale/.02,1e-13,stats.direction,"smooth additivity");
            compare(multiple[j],-2.*d[j],scale/.02,1e-13,stats.direction,"smooth homogeneity");}
        ++stats.smooth;
    }
    // Continuous ties: compare the positive-time directional limit, not a
    // centered difference which would average distinct branches.
    for(auto kind:{ReconstructionKind::legacy,ReconstructionKind::mc})
      for(double ratio:{0.,.5,1.,1./3.,3.})for(double sign:{-1.,1.})for(double dl:{-.2,.2}){
        if(kind==ReconstructionKind::legacy&&ratio!=0.&&ratio!=.5&&ratio!=1.)continue;
        if(kind==ReconstructionKind::mc&&ratio!=0.&&ratio!=1./3.&&ratio!=3.)continue;
        const ScalarDirection l{ratio*sign,dl},r{sign,0.};
        const auto s=limitedSlopeDirection(l,r,1.,kind);check(!s.smooth&&s.directional,"tie classification");
        const auto ref=nativeSlopes(l.value,r.value,1.,kind),p=nativeSlopes(l.value+1e-6*dl,r.value,1.,kind);
        const auto d=directions(s);
        for(int j=0;j<3;++j)compare(d[j],(p[j]-ref[j])/1e-6,1.,5e-7,stats.direction,"one-sided limiter tie");
        ++stats.ties;
    }
    // The legacy ratio fallback is discontinuous at the threshold; mark
    // it unsafe even when a particular perturbation stays on one side.
    auto cutoff=limitedSlopeDirection({2e-22,.1e-22},{1e-22,.2e-22},1.,ReconstructionKind::legacy);
    check(!cutoff.smooth&&!cutoff.directional,"cutoff must fail closed");++stats.guards;
    auto sign=limitedSlopeDirection({0.,1e-22},{.5e-22,0.},1.,ReconstructionKind::legacy);
    check(!sign.smooth&&!sign.directional,"fallback sign jump must fail closed");++stats.guards;
    for(auto kind:{ReconstructionKind::legacy,ReconstructionKind::mc}){
        const auto fixed=limitedSlopeDirection({0.,0.},{1.,2.},1.,kind,true,false);
        check(fixed.smooth&&fixed.directional&&fixed.center.value==0.&&fixed.center.derivative==0.,"fixed first endpoint");
        const auto last=limitedSlopeDirection({1.,.2},{0.,0.},1.,kind,false,true);
        const auto ref=nativeSlopes(1.,0.,1.,kind),p=nativeSlopes(1.+1e-6*.2,0.,1.,kind);
        check(last.smooth&&last.directional,"fixed last endpoint");
        for(int j=0;j<3;++j)compare(directions(last)[j],(p[j]-ref[j])/1e-6,1.,1e-9,stats.direction,"last endpoint direction");
        ++stats.guards;
    }
    auto zero=limitedSlopeDirection({0.,.1},{0.,0.},1.,ReconstructionKind::legacy,false,true);
    check(!zero.smooth&&zero.directional&&zero.center.value==0.&&zero.center.derivative>0.,"zero last stencil direction");++stats.guards;
}
double pressure(double a,FaceMaterial m){return m.kind==WallKind::vein?vein::pressure(a,m.a0,m.beta):m.beta*(std::sqrt(a/m.a0)-1.);}
double inverse(double p,FaceMaterial m){if(m.kind==WallKind::vein)return m.a0*vein::ratioFromPressure(p/m.beta);return m.a0*std::pow(1.+p/m.beta,2);}
using Six=std::array<double,6>;
std::vector<Six> oracle(std::span<const FaceDirection> cells,std::span<const FaceMaterial> mat,std::span<const FaceMaterial> faces,
    double dx,ReconstructionKind kind,bool balanced,double t){
    const auto n=cells.size();std::vector<double> a(n),q(n);std::vector<Six> result(n);
    for(std::size_t j=0;j<n;++j){a[j]=cells[j].area+t*cells[j].dArea;q[j]=cells[j].flow+t*cells[j].dFlow;if(balanced)a[j]=pressure(a[j],mat[j]);}
    for(std::size_t j=0;j<n;++j){
        auto sa=nativeSlopes(j?a[j]-a[j-1]:0.,j+1<n?a[j+1]-a[j]:0.,dx,kind);
        auto sq=nativeSlopes(j?q[j]-q[j-1]:0.,j+1<n?q[j+1]-q[j]:0.,dx,kind);
        double al=a[j]-.5*dx*sa[0],ar=a[j]+.5*dx*sa[1];
        if(balanced){al=inverse(al,faces[j]);ar=inverse(ar,faces[j+1]);}
        result[j]={al,q[j]-.5*dx*sq[0],ar,q[j]+.5*dx*sq[1],sa[2],sq[2]};
    }
    return result;
}
void vessels(Stats& stats){
    constexpr std::size_t n=5;constexpr double dx=.01;
    for(int mode:{0,1,2})for(auto kind:{ReconstructionKind::legacy,ReconstructionKind::mc})for(int sign:{-1,1})for(int pattern:{0,1,2}){
        const bool balanced=mode!=0;const auto wall=mode==2?WallKind::vein:WallKind::artery;
        std::array<FaceMaterial,n> mat{};std::array<FaceMaterial,n+1> faces{};std::array<FaceDirection,n> cells{};
        std::array<ReconstructedCellDirection,n> out{};
        const std::array<double,n> shape{0.,.3,.81,1.1,1.8};
        for(std::size_t j=0;j<n+1;++j)faces[j]={3e-5*(1.-.03*j),(mode==2?40.:6e4)*(1.+.06*j),1060.,wall};
        for(std::size_t j=0;j<n;++j){
            mat[j]={.5*(faces[j].a0+faces[j+1].a0),.5*(faces[j].beta+faces[j+1].beta),1060.,wall};
            const double p=(mode==2?15.:500.)*(pattern==0?shape[j]:pattern==1?-shape[j]:shape[n-1-j]);
            const double a=balanced?inverse(p,mat[j]):3e-5*(.95+.035*shape[j]);
            const double c=wall==WallKind::vein?vein::speed(a,mat[j].a0,mat[j].beta,1060.):std::sqrt(mat[j].beta*std::sqrt(a/mat[j].a0)/2120.);
            cells[j]={a,sign*(1e-8+1e-8*shape[j]),.002*a*std::cos(j+.3),.001*a*c*std::sin(j+.4)};
        }
        reconstructCellDirections(cells,mat,faces,dx,kind,balanced,out);
        const auto v=oracle(cells,mat,faces,dx,kind,balanced,0.);
        const auto p=oracle(cells,mat,faces,dx,kind,balanced,2e-5),m=oracle(cells,mat,faces,dx,kind,balanced,-2e-5);
        for(std::size_t j=0;j<n;++j){
            const auto& x=out[j];check(x.directional&&x.smooth,"smooth vessel fixture landed on branch boundary");
            const Six a{x.left.area,x.left.flow,x.right.area,x.right.flow,x.limitedGradient.value,x.flowGradient.value};
            const Six d{x.left.dArea,x.left.dFlow,x.right.dArea,x.right.dFlow,x.limitedGradient.derivative,x.flowGradient.derivative};
            const Six scale{3e-5,3e-5,3e-5,3e-5,balanced?mat[j].beta/dx:3e-5/dx,3e-5/dx};
            for(int k=0;k<6;++k){compare(a[k],v[j][k],scale[k],1e-12,stats.primal,"vessel reconstruction value");compare(d[k],(p[j][k]-m[j][k])/4e-5,scale[k],3e-7,stats.direction,"vessel reconstruction derivative");}
        }
        ++stats.networks;
    }
}
void invalid(Stats& stats){
    const auto reject=[&](auto run){bool caught=false;try{run();}catch(const std::exception&){caught=true;}check(caught,"invalid reconstruction accepted");++stats.invalid;};
    const double nan=std::numeric_limits<double>::quiet_NaN();
    reject([&]{limitedSlopeDirection({nan,0.},{1.,0.},1.,ReconstructionKind::mc);});
    reject([&]{limitedSlopeDirection({1.,0.},{1.,0.},0.,ReconstructionKind::legacy);});
    reject([&]{limitedSlopeDirection({1.,0.},{1.,0.},1.,ReconstructionKind::mc,true,false);});
    reject([&]{limitedSlopeDirection({1.,0.},{1.,0.},1.,static_cast<ReconstructionKind>(99));});
    std::array<FaceDirection,1> cells{{{3e-5,0.,1e-7,1e-8}}};
    std::array<FaceMaterial,1> mat{{{3e-5,6e4,1060.}}};
    std::array<FaceMaterial,2> faces{mat[0],mat[0]};std::array<ReconstructedCellDirection,1> out{};
    for(auto k:{ReconstructionKind::legacy,ReconstructionKind::mc}){
        reconstructCellDirections(cells,mat,faces,1.,k,false,out);
        check(out[0].smooth&&out[0].directional&&out[0].left.area==cells[0].area&&out[0].right.dArea==cells[0].dArea&&out[0].flowGradient.derivative==0.,"single-cell endpoint convention");
    }
    reject([&]{reconstructCellDirections(cells,mat,std::span(faces).first(1),1.,ReconstructionKind::mc,false,out);});
    reject([&]{auto bad=cells;bad[0].area=0.;reconstructCellDirections(bad,mat,faces,1.,ReconstructionKind::mc,false,out);});
    reject([&]{auto bad=cells;bad[0].flow=1.;reconstructCellDirections(bad,mat,faces,1.,ReconstructionKind::mc,false,out);});
    reject([&]{auto bad=faces;bad[1].rho=1020.;reconstructCellDirections(cells,mat,bad,1.,ReconstructionKind::mc,false,out);});
}
}
void flatMC(){
    const FaceMaterial m{3e-5,6e4,1060.};
    std::array<FaceMaterial,3> mat{m,m,m};
    std::array<FaceMaterial,4> faces{m,m,m,m};
    std::array<FaceDirection,3> cells{{{m.a0,0.,0.,0.},{m.a0,0.,1e-7,1e-8},{m.a0,0.,2e-7,2e-8}}};
    std::array<ReconstructedCellDirection,3> out{};
    const auto middle=[&](bool freeze){
        reconstructCellDirections(cells,mat,faces,1.,ReconstructionKind::mc,false,out,freeze);
        return out[1];
    };
    const auto strict=middle(false),fixed=middle(true);
    check(!strict.smooth&&strict.directional&&!strict.krylovLinear&&strict.flowGradient.derivative>0.,
          "MC directional slope lost");
    check(!fixed.smooth&&!fixed.directional&&fixed.krylovLinear&&fixed.flowGradient.derivative==0.&&
          fixed.left.dArea==cells[1].dArea&&fixed.right.dFlow==cells[1].dFlow,"flat MC selection");
    cells[2].flow=1e-7;
    check(middle(true).krylovLinear&&middle(true).flowGradient.derivative==0.,"one-sided plateau");
    // Check the centered derivative against an independent difference
    // of the two outer probes. The middle probe must cancel.
    for (double sign : {-1.,1.}) for (double ratio : {1.,3.}) {
        cells[1].flow=sign*ratio*0x1p-24;
        cells[2].flow=sign*0x1p-22;
        for (double d : {-1.,1.}) {
            cells[0].dFlow=-0x1p-28;
            cells[1].dFlow=d*0x1p-23;
            cells[2].dFlow=0x1p-26;
            const auto raw=middle(false),selected=middle(true);
            check(!raw.smooth&&raw.directional&&!raw.krylovLinear,"strict MC tie");
            check(!selected.smooth&&!selected.directional&&selected.krylovLinear,
                  "Newton MC tie classification");
            check(selected.flowGradient.value==sign*0x1p-23&&
                  selected.flowGradient.derivative==.5*(cells[2].dFlow-cells[0].dFlow),
                  "centered MC gradient");
            check(selected.left.flow==raw.left.flow&&selected.right.flow==raw.right.flow,
                  "MC selection changed primal faces");
        }
        const double saved=cells[2].flow;
        cells[2].flow=saved*(1.+4.*std::numeric_limits<double>::epsilon());
        check(!middle(true).krylovLinear,"near tie silently accepted");
    }
}
int main()try{
    flatMC();
    Stats s;limiters(s);vessels(s);invalid(s);
    check(s.smooth==84&&s.ties==24&&s.guards==5&&s.networks==36&&s.invalid==8,"test coverage");
    std::cout<<std::setprecision(12)<<"limiter smooth="<<s.smooth<<" ties="<<s.ties<<" guards="<<s.guards
             <<" vessel cases="<<s.networks<<" invalid="<<s.invalid<<" max_scaled_value_error="<<s.primal<<" max_scaled_direction_error="<<s.direction<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
