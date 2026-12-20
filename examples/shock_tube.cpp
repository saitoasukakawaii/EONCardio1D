#include <eoncardio1d/ShockTube.hpp>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <numbers>
#include <array>
#include <cstdlib>
#ifdef EON_COMPARE_NATIVE
#include <Artery.h>
#ifdef EON_TUBE_NO_FFTW
// A link guard for a reduced test build only. No structured tree is used.
extern "C" void impedance_driver_(int*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*){std::abort();}
#endif
#endif
using namespace eon::cardio1d::shock;
struct Case {std::string name; Law l,r; U left,right; double length,gate,end;};
std::vector<Case> cases(){
    Law a{3.14e-4,20005,0,1000},v{3.14e-4,333,0,1000,true};
    Law m{.5*3.1353e-4,58725,3999.66,1050},b{3.1353e-4,587250,0,1050};
    Law x{1.1e-4,5,1333.22,1050,true},y{1.3e-4,50,666.61,1050,true};
    Law g{2*3.1353e-4,58725,9999.15,1050},h{3.1353e-4,587250,11332.37,1050};
    auto rest=[](Law k){double t=1+(80*133.322-k.pe)/k.k;return U{k.a0*t*t,0};};
    return {
        {"A1",a,a,{3.5e-4,0},{3.e-4,0},.5,.5,.05},
        {"A2",a,a,{1.e-3,0},{1.e-4,0},.5,.5,.04},
        {"V6",v,v,{1.9e-4,1.9e-4},{2.2e-4,1.1e-4},.5,.3,.15},
        {"J2",m,b,{1.6*m.a0,1.6*m.a0},{1.05*b.a0,0},.2,.3,.007},
        {"J3",x,y,{.9*x.a0,0},{1.6*y.a0,0},.2,.3,.025},
        {"WB",g,h,rest(g),rest(h),.2,.5,.1},
        {"T1",g,h,{1.0228*g.a0,0},{.9977*h.a0,0},.2,.5,.1},
        {"T1early",g,h,{1.0228*g.a0,0},{.9977*h.a0,0},.2,.5,.004},
        {"COL",a,a,{a.a0,8*a.a0},{a.a0,-8*a.a0},.5,.5,.02},
        {"EXT",a,a,{1.e-3,0},{1.e-5,0},.5,.5,.012}
    };
}
void run(const Case& t,int n,std::string scheme,double cfl,std::ostream& summary,std::ostream& profile){
    int cut=int(std::round(n*t.gate));
    // J3: the fan head reaches the nominal right boundary before tEnd.
    // Extend that side by 0.10 m. Report profiles on the paper's domain.
    const int total=n+(t.name=="J3"?n/2:0);
    std::vector<U> u(total,t.right);
    std::vector<Law> law(total,t.r);
    std::fill_n(u.begin(),cut,t.left);
    std::fill_n(law.begin(),cut,t.l);
    const double dx=t.length/n;
    double time=0,amin=std::min(t.left.a,t.right.a);
    int steps=0,bad=-1;
    double firstQ=0,minBad=0;
    Tube solver(total);
    const bool native=scheme=="legacy"||scheme=="mc";
    std::string status="ok";
#ifdef EON_COMPARE_NATIVE
    std::array<VesselMesh,1> grid{{{n,t.length,dx}}};
    NetworkStorage store(grid,{{0}});
    GeometryWorkspace geom(n);
    Workspace w(n);
    std::unique_ptr<Artery> ptr;
    if(native){
        auto cfg=YAML::Load("blood: {rho: 1000, mu: 0, sigma: 0.5}\nsolver: {Period: 1}\n");
        cfg["blood"]["rho"]=t.l.rho;
        if(t.name.starts_with("T1")||t.name=="WB")cfg["testCase"]="test1";
        auto node=YAML::Load("{label: tube, sn: 1, tn: 2, Pd: 0, hR: 0.1}");
        node["L"]=t.length;node["M"]=n;node["R0"]=std::sqrt(t.l.a0/std::numbers::pi);
        node["reconstruction"]=scheme;
        if(t.l.venous){node["vesselType"]="vein";node["K"]=t.l.k;}else node["E"]=7.5*t.l.k;
        ptr=std::make_unique<Artery>(cfg,node,store,0,geom);
        auto& v=*ptr;
        if(std::abs(v.beta[0]/t.l.k-1)>1e-13||std::abs(v.A0[0]/t.l.a0-1)>1e-13||v.Cf!=0||v.rho!=t.l.rho)
            throw std::runtime_error("native material mismatch");
        for(int j=0;j<n;++j){
            if(t.name.starts_with("T1")&&(std::abs(v.Aold[j]-u[j].a)>1e-17||v.beta[j]!=law[j].k||v.Pext[j]!=law[j].pe))
                throw std::runtime_error("native test1 initial data mismatch");
            v.Aold[j]=u[j].a;v.Qold[j]=u[j].q;
        }
        v.A0Star=t.left.a;v.AMStar=t.right.a;v.Q0Star=t.left.q;v.QMStar=t.right.q;
    }
#else
    if(native)throw std::logic_error("native comparator not linked");
#endif
    try{
        while(time<t.end){
            if(++steps>200000)throw std::runtime_error("step limit");
            if(!native)time+=solver.step(u,law,t.left,t.right,dx,t.end-time,cfl,scheme=="godunov2");
#ifdef EON_COMPARE_NATIVE
            else{
                double speed=0;
                for(int j=0;j<n;++j)speed=std::max(speed,law[j].radius(u[j]));
                double dt=std::min(t.end-time,cfl*dx/speed);
                Artery& v=*ptr;
                v.reconstructCellBoundaryValue(v.Qold,v.Aold,dt,w.reconstruction);
                for(int j=0;j<n;++j)if(!valid({v.cellAl_hat[j],v.cellQl_hat[j]})||!valid({v.cellAr_hat[j],v.cellQr_hat[j]}))
                    throw std::runtime_error("inadmissible predicted face");
                v.solverEuler(dt,w.euler);
                if(v.badCell>=0){
                    bad=v.badCell;minBad=v.Aold[bad];
                    throw std::runtime_error("inadmissible updated cell");
                }
                for(int j=0;j<n;++j)u[j]={v.Aold[j],v.Qold[j]};
                time+=dt;
            }
#endif
            for(U z:u){
                if(!valid(z))throw std::runtime_error("invalid state");
                amin=std::min(amin,z.a);
                if(steps==1)firstQ=std::max(firstQ,std::abs(z.q));
            }
        }
    }catch(const std::exception& e){status=e.what();}
    double vol=0;
    for(auto z:u)vol+=dx*z.a;
    for(int j=0;j<n;++j){
        profile<<t.name<<','<<n<<','<<scheme<<','<<cfl<<','<<j<<','<<u[j].a<<','<<u[j].q<<'\n';
    }
    double v0=dx*(cut*t.left.a+(total-cut)*t.right.a);
    summary<<t.name<<','<<n<<','<<scheme<<','<<cfl<<','<<status<<','<<steps<<','<<solver.retries<<','<<solver.firstOrderSteps<<','
           <<time<<','<<amin<<','<<(vol-v0-time*(t.left.q-t.right.q))/v0<<','<<firstQ<<','<<bad<<','<<minBad<<'\n';
    if(!native&&status!="ok")throw std::runtime_error(t.name+" "+status);
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: shock_tube OUTPUT_PREFIX");
    std::string p=argv[1];
    std::ofstream s(p+"_runs.csv"),d(p+"_cells.csv");
    s.exceptions(std::ios::failbit|std::ios::badbit);d.exceptions(std::ios::failbit|std::ios::badbit);
    s<<std::setprecision(17)<<"case,N,method,CFL,status,steps,retries,low_order_steps,time,min_A,vol_residual,first_max_abs_Q,bad_cell,bad_A\n";
    d<<std::setprecision(17)<<"case,N,method,CFL,j,A,Q\n";
    for(auto t:cases()){
        if(t.l!=t.r){
            auto z=connect(t.left,t.right,t.l,t.r);
            std::cout<<std::setprecision(12)<<t.name<<" traces "<<z.l.a<<" "<<z.l.u()<<" "<<z.r.a<<" "<<z.r.u()<<"\n";
        }
        for(int n:{100,200,400}){
#ifdef EON_COMPARE_NATIVE
            if(t.l==t.r||t.name.starts_with("T1")||t.name=="WB")for(std::string name:{"legacy","mc"})for(double cfl:{.45,.9})run(t,n,name,cfl,s,d);
#endif
            run(t,n,"godunov2",.45,s,d);
        }
    }
    s.close();d.close();return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
