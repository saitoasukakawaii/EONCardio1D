#include "eoncardio1d/JunctionRiemann.hpp"
#include <iostream>
#include <numbers>
#include <vector>
#include <string_view>
#include <random>
#include <map>
using namespace eon::cardio1d::jrs;
constexpr auto A=Law::artery,V=Law::vein;
Ray ray(Law law,double diameter,double reference,double pe,double index,double ratio) {
    const double a0=std::numbers::pi*std::pow(diameter*.0005,2);
    const double beta=1000.*std::pow(.01*reference,2)/(law==A?.5:11.5);
    Tube t{law,a0,beta,1000.,pe*133.322};
    return {t,ratio*a0,index*t.c(a0*ratio)};
}
void require(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }
void near(double a,double b,double eps) { require(std::abs(a-b)<=eps,"numeric mismatch"); }

// Murillo & García-Navarro (2021), doi:10.3390/sym13091658.
// Tables 1-3, converted to outward SI orientation. R = decompression,
// S = compression, C = sonic fan, I = fixed supercritical inflow.
// Verify the nonlinear wave equations using numerical quadrature of the
// power law, without using the solver's primitives or root finder.
void replay(const char* name,std::string_view pattern,std::vector<Ray> rays) {
    std::cout<<name<<" "<<pattern<<std::endl;
    const auto s=solve(rays);
    require(pattern.size()==rays.size(),"fixture");
    long double mass=0.;
    for (std::size_t i=0;i<rays.size();++i) {
        const auto& r=rays[i]; const auto& t=r.tube; const auto& v=s.face[i];
        require(pattern[i]=="URSCI"[int(v.wave)],"unexpected wave pattern");
        const long double m=t.law==A?.5L:10.L, n=t.law==A?0.L:-1.5L;
        const long double x=r.area/t.a0, y=v.area/t.a0;
        auto speed2=[&](long double z) {return t.beta/t.rho*(m*std::pow(z,m)-n*std::pow(z,n));};
        const long double c=std::sqrt(speed2(y));
        const long double h=t.offset+t.beta*(std::pow(y,m)-std::pow(y,n))+.5L*t.rho*v.velocity*v.velocity;
        if(pattern[i]=='C') {
            near(v.velocity,-c,1e-9);
            require(h>=s.head,"sonic head inequality");
        } else if(pattern[i]=='I') {
            require(v.velocity < -c && v.area==r.area && v.velocity==r.velocity,"incoming state");
        } else {
            near(h,s.head,1e-6);
            if (pattern[0]=='I') require(v.velocity>c,"outgoing supercritical");
            else require(std::abs(v.velocity)<c,"expected subcritical");
        }
        // Simpson on relative area. For shocks the integral is delta Phi / A0.
        constexpr int N=2048;
        const long double dz=(y-x)/N;
        long double integral=0;
        for (int j=0;j<=N;++j) {
            const auto z=x+dz*j;
            const int w=(j==0 || j==N)?1:(j%2?4:2);
            integral+=w*(pattern[i]=='S'?speed2(z):std::sqrt(speed2(z))/z);
        }
        integral*=dz/3;
        if (pattern[i]=='S') {
            const long double speed=(y*v.velocity-x*r.velocity)/(y-x);
            require(speed>0 && speed>r.velocity+std::sqrt(speed2(x)) && speed<v.velocity+c,"Lax");
            near(speed*(y*v.velocity-x*r.velocity),
                 y*v.velocity*v.velocity-x*r.velocity*r.velocity+integral,1e-8);
        } else near(v.velocity-r.velocity,integral,1e-9);
        mass+=t.a0*y*v.velocity;
    }
    near(mass,0.,2e-14);
}

void controls() {
    Ray l=ray(A,5.,500.,0.,0.,1.);
    auto r=l;
    r.tube={Law::cuff,9e-6,3333.,1000.,13332.2,{{.04,.02,1.}}};
    r.area=r.tube.a0*std::exp(-4.);
    auto pair=std::array{l,r};
    auto rest=solve(pair);
    near(rest.face[0].q,0.,1e-16); near(rest.face[1].q,0.,1e-16);
    // Deeply collapsed positive equilibrium, without an area clamp.
    pair[1].tube.offset=39996.6; pair[1].area=r.tube.a0*std::exp(-12.);
    rest=solve(pair);
    near(rest.face[1].area,pair[1].area,1e-20);
    pair={l,l};
    pair[0].tube.offset=1000.;
    const auto free=solve(pair);
    pair[0].resistance=1e8; pair[1].loss=1.2;
    for(int k=0;k<2;++k) {
        const auto s=solve(pair);
        const double q=s.face[1].q;
        require((k?-q:q)>0 && std::abs(q)<free.face[1].q,"loss and reversal");
        const double expected=1e8*q*q+600.*std::abs(q)*q*q/(l.area*l.area);
        near(s.dissipatedPower,expected,1e-12);
        std::swap(pair[0].tube.offset,pair[1].tube.offset);
    }
    pair={l,l}; pair[0].velocity=-6.; pair[1].velocity=6.;
    auto through=solve(pair);
    near(through.face[0].velocity,-6.,1e-8);
    near(through.face[1].velocity,6.,1e-8);
    pair[1].velocity=-6.;
    auto collision=solve(pair);
    for(int i=0;i<2;++i) require(collision.face[i].wave==Wave::shock &&
        collision.face[i].waveSpeed>0 && std::abs(collision.face[i].velocity)<1e-9,"opposing inflows");
    auto reject=[](const auto& rays) {
        try { (void)solve(rays); } catch(const std::exception&) {return;}
        throw std::runtime_error("invalid data accepted");
    };
    pair={l,r}; pair[1].area=r.tube.upper(); reject(pair);
    pair={l,r}; pair[0].loss=-1.; reject(pair);
    pair={l,r}; pair[0].area=0.; reject(pair);
    pair={l,r}; pair[1].tube.rho=999.; reject(pair);
    pair={l,r}; pair[0].velocity=30.; reject(pair);
}

// Optional robustness sweep. Count rejections explicitly. The broader
// envelope approaches the wall singularity and is not an acceptance gate.
void sweep(int count,double width) {
    std::mt19937_64 rng(193118);
    auto sample=[&](){return std::uniform_real_distribution<>(0.,1.)(rng);};
    std::map<std::string,int> rejected;
    double worst=0.;
    for(int k=0;k<count;++k) {
        std::array<Ray,4> rays{};
        const std::size_t n=2+k%3;
        for(std::size_t j=0;j<n;++j) {
            auto law=static_cast<Law>(rng()%3);
            Tube t{law,(.5+sample())*1e-5,law==V?500.:60000.,1060.,
                   law==Law::cuff?sample()*25000:10000.+sample()*6000,{{.04,.02,1.}}};
            double a=t.a0*(law==V?.4+sample()*.75:law==Law::cuff?.01+2.9*sample():.8+sample()*.5);
            rays[j]={t,a,(sample()*width-.5*width)*t.c(a),1e7*sample(),.3*sample()};
        }
        Solution s{};
        try { s=solve({rays.data(),n}); }
        catch(const std::runtime_error& e) { ++rejected[e.what()]; continue; }
        catch(const std::domain_error& e) { ++rejected[e.what()]; continue; }
        worst=std::max(worst,std::abs(s.imbalance));
        require(s.dissipatedPower>=0 && s.constraintPower>=-1e-12,"negative subcritical work");
    }
    std::cout<<count<<" nodes, |SI| <= "<<width*.5<<", max accepted mass error "<<worst<<'\n';
    for(const auto& [reason,n]:rejected) std::cout<<reason<<" "<<n<<'\n';
    require(worst<1e-13 && (width>1. || rejected.empty()),"mixed tube stress test");
}

int main(int argc,char** argv) try {
    if(argc==2 && std::string_view(argv[1])=="--stress") {
        sweep(25000,.7);
        sweep(10000,1.98);
        return 0;
    }
    // Reproducer for a stiff cuff coupled to a vein. The final area
    // cannot resolve a fixed absolute tolerance on total pressure.
    const Ray stiff{{Law::cuff,1.25314747971804e-5,60000.,1060.,13749.15634139516,{{.04,.02,1.}}},
        3.539069762001399e-5,-3.394762911901402,9500264.497228859,.2048342617829243};
    const Ray vein{{V,5.453464877620398e-6,500.,1060.,13166.89744790489},
        4.795102013457667e-6,-.05753437182934102,5953536.079618438,.1777741264146616};
    const auto stiffResult=solve(std::array{stiff,vein});
    near(stiffResult.face[0].head,stiffResult.face[1].head,1e-4);
    near(stiffResult.imbalance,0.,1e-14);
    controls();
    replay("2V1","RS",{ray(A,25.231,299.07,0.0,-0.01,2.400),ray(A,22.568,346.41,0.0,0,1.125)});
    replay("2V2","SR",{ray(A,25.231,299.07,0.0,0,1.600),ray(A,22.568,346.41,0.0,0,1.500)});
    replay("2V3","SS",{ray(A,25.231,299.07,0.0,-0.12,1.600),ray(A,22.568,346.41,0.0,0,1.504)});
    replay("2V4","RS",{ray(V,6.000,479.58,0.0,-0.01,1.132),ray(V,6.293,61.91,0.0,0.29,1.026)});
    replay("2V5","SR",{ray(V,6.000,61.91,0.0,-0.29,1.026),ray(V,6.148,619.14,0.0,0.01,1.078)});
    replay("2V6","SS",{ray(V,6.000,61.91,0.0,-0.33,1.210),ray(V,6.434,391.58,0.0,-0.02,1.027)});
    replay("2V7","RR",{ray(V,6.000,61.91,0.0,0.21,1.096),ray(V,6.148,339.12,0.0,0.02,1.044)});
    replay("2V8","IR",{ray(A,11.284,2.14,0.0,-3.47,0.010),ray(A,11.284,1.98,0.0,3.39,0.012)});
    replay("2V9","IR",{ray(A,11.284,2.14,0.0,-3.47,0.010),ray(A,11.284,1.98,0.0,2.09,0.100)});
    replay("SubAtm1","RS",{ray(V,15.958,107.24,0.0,0,1.000),ray(V,15.958,107.24,-4.0,0,1.000)});
    replay("SubAtm2","CS",{ray(V,15.958,107.24,0.0,0,1.000),ray(V,15.958,107.24,-4.9,0,1.000)});
    replay("SubAtm3","CS",{ray(V,15.958,107.24,0.0,0,1.000),ray(V,15.958,107.24,-10.0,0,1.000)});
    replay("3V3","CSS",{ray(V,27.000,119.27,0.0,0,0.500),ray(V,19.092,125.04,-100.0,0,1.000),ray(V,19.092,125.04,-100.0,0,1.000)});
    replay("3V1","RSS",{ray(V,27.000,119.27,0.0,0,0.500),ray(V,19.092,125.04,-10.0,0,1.000),ray(V,19.092,125.04,-10.0,0,1.000)});
    replay("3V2","CSS",{ray(V,27.000,119.27,0.0,0,0.500),ray(V,19.092,125.04,-40.0,0,1.000),ray(V,19.092,125.04,-40.0,0,1.000)});
    replay("4V1","CRSS",{ray(V,30.500,511.00,0.0,0,1.200),ray(V,30.500,511.00,0.0,0,1.100),ray(V,30.500,511.00,-40.0,0,0.900),ray(V,30.500,511.00,-80.0,0,0.800)});
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
