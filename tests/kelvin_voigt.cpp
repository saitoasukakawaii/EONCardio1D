#include "KelvinVoigt.h"
#include "eoncardio1d/CoupledNetwork.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>

using namespace eon::cardio1d;
namespace {
constexpr double pi=std::numbers::pi;
void check(bool ok,const char* why) {
    if(!ok) throw std::runtime_error(why);
}

Vector step(const Vector& a,const Vector& a0,const Vector& cv,Vector q,double dx,double dt) {
    Vector scratch(q.size()+3, -77.);
    kelvin_voigt::diffuse<double>(a,q,a0,cv,dx,dt,scratch,[](double x){return std::sqrt(x);});
    check(scratch.at(q.size())==-77.,"oversized scratch overwritten");
    return q;
}

void balance() {
    // Deliberately unequal A, A0 and materials, including reversing flow.
    const Vector a{1.3e-4, 1.1e-4, 8.e-5, 9.7e-5, 3.e-5};
    const Vector a0{1.2e-4, 1.e-4, 8.2e-5, 8.3e-5, 3.5e-5};
    const Vector cv{.14,.077,.087,.013,.11}, q{2.e-6,4.e-6,-1.e-5,6.e-6,-2.e-6};
    const Vector flat(a.size(),-4.e-6);
    constexpr double dx=.003;
    long double mean=0., sum=0.;
    for(std::size_t i=0;i<a.size();++i){mean+=q[i]/a[i];sum+=1./a[i];}
    mean/=sum;
    for(double dt:{1.e-11,1.e-6,.00015,.03,1.e18}) {
        check(step(a,a0,cv,flat,dx,dt)==flat,"steady flow changed");
        const auto x=step(a,a0,cv,q,dx,dt);
        long double change=0.,norm=0.,oldE=0.,newE=0.,timeLoss=0.,wallLoss=0.;
        const auto flux=[&](std::size_t j) {
            if(j==0||j==a.size())return 0.;
            const double l=cv[j-1]/std::sqrt(a[j-1]*a0[j-1]),r=cv[j]/std::sqrt(a[j]*a0[j]);
            return 2.*l*r/(l+r)*(x[j]-x[j-1])/dx;
        };
        for(std::size_t i=0;i<a.size();++i) {
            check(x[i]>=-1.e-5 && x[i]<=6.e-6,"maximum principle");
            change+=(x[i]-q[i])/a[i];norm+=std::abs(q[i])/a[i];
            oldE+=.5*q[i]*q[i]/a[i]*dx;newE+=.5*x[i]*x[i]/a[i]*dx;
            timeLoss+=.5*(x[i]-q[i])*(x[i]-q[i])/a[i]*dx;
            if(i)wallLoss+=dt*flux(i)*(x[i]-x[i-1]);
            if(dt<1.)
                check(std::abs((x[i]-q[i])/a[i]-dt*(flux(i+1)-flux(i))/dx)<4.e-14,
                      "face stress imbalance");
            else
                check(std::abs(x[i]-mean)<2.e-20,"stiff weighted limit");
        }
        check(std::abs(change)<3.e-15*norm,"weighted momentum drift");
        check(newE<=oldE && wallLoss>=0.,"active diffusion");
        if(dt<1.)check(std::abs(oldE-newE-wallLoss-timeLoss)<2.e-14*oldE,"energy balance");
    }
}

void cosine() {
    // Exact Neumann mode in a straight tube. dt ~ dx^2, so the combined
    // spatial and backward Euler errors both scale with dx^2 here.
    constexpr double length=.1, cv=.08, duration=.001;
    double prev=1.;
    for(int n:{10,20,40,80,160}) {
        const int steps=n*n/10;
        const double dx=length/n,dt=duration/steps,k=3.*pi/length;
        const Vector a(n,1.e-4), material(n,cv);
        Vector initial(n);
        for(int j=0;j<n;++j) initial[j]=std::cos(k*dx*(j+.5));
        Vector q=initial;
        for(int s=0;s<steps;++s) q=step(a,a,material,q,dx,dt);
        const double exact=std::exp(-cv*k*k*duration);
        const double discrete=std::pow(1.+4.*cv*dt*std::pow(std::sin(.5*k*dx)/dx,2),-steps);
        double err=0.;
        for(int j=0;j<n;++j) {
            err=std::max(err,std::abs(q[j]-exact*initial[j]));
            check(std::abs(q[j]-discrete*initial[j])<5.e-13,"discrete cosine attenuation");
        }
        std::cout<<"cells="<<n<<" max_mode_error="<<err<<'\n';
        check(err<prev*.30,"diffusion refinement");
        prev=err;
    }
    check(prev<.00016,"fine cosine error");
}

YAML::Node config() {
    return YAML::Load(R"(
blood: {rho: 1050, mu: 0.0025, sigma: 0.5}
solver: {Period: 0.827, Ccfl: 0.7, couplingElasticViscoPorts: true}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 20, Rp: 0.012, Rd: 0.008, E: 1200000, h0: 0.0005,
     Pd: 3000, Pinit: 6000, Pext: 100, reconstruction: mc, viscoelastic_model: kelvin_voigt,
     phi_visco: 3000, inlet: external, outletType: external}
)");
}

void wall(const VesselSnapshot& f,double h) {
    check(f.staticPressurePa.empty()&&f.waveSpeedMPerS.empty()&&f.previousArea.size()==20&&
          f.viscoelasticPressurePa.size()==20,"unexpected viscoelastic snapshot layout");
    const double beta=4./3.*std::sqrt(pi)*1.2e6*.0005;
    const double gamma=2./3.*std::sqrt(pi)*3000.*.0005;
    for(int i=0;i<20;++i) {
        const double r0=.012-.004*f.positionM[i]/.1;
        const double a0=pi*r0*r0;
        const double da=h==0.?0.:(f.area[i]-f.previousArea[i])/h;
        const double p=3100.+beta/a0*(std::sqrt(f.area[i])-std::sqrt(a0))+
                       gamma/(a0*std::sqrt(f.area[i]))*da;
        check(std::abs(f.viscoelasticPressurePa[i]-p)<1.e-8,"constitutive pressure");
    }
}

void endWork() {
    constexpr double rho=1060.,dx=.005,h=.00015;
    const Vector a{1.3e-4,1.1e-4,8.e-5,9.7e-5,3.e-5};
    const Vector a0{1.2e-4,1.e-4,8.2e-5,8.3e-5,3.5e-5};
    const Vector cv{.14,.077,.087,.013,.11},q{2.e-6,4.e-6,-1.e-5,6.e-6,-2.e-6};
    auto k=[&](int i) {
        const double l=cv[i]/std::sqrt(a[i]*a0[i]), r=cv[i+1]/std::sqrt(a[i+1]*a0[i+1]);
        return 2.*l*r/(l+r);
    };
    const double left=-rho*k(0)*(q[1]-q[0])/dx,right=-rho*k(3)*(q[4]-q[3])/dx;
    for(bool atRight:{false,true}) {
        const double p=kelvin_voigt::gradientPressure<double>(a,q,a0,cv,dx,rho,atRight,
            [](double x){return std::sqrt(x);});
        check(std::abs(p-(atRight?right:left))<1.e-10,"harmonic boundary stress");
    }
    auto rhs=q;
    kelvin_voigt::applyEndPressure<double>(a,rhs,dx,rho,h,left,right);
    const auto x=step(a,a0,cv,rhs,dx,h);
    long double change=0.,energy=0.,timeLoss=0.,wallLoss=0.;
    for(int i=0;i<5;++i) {
        change+=rho*dx*(x[i]-q[i])/a[i];
        energy+=.5*rho*dx*(x[i]*x[i]-q[i]*q[i])/a[i];
        timeLoss+=.5*rho*dx*std::pow(x[i]-q[i],2)/a[i];
        if(i<4)wallLoss+=rho*h*k(i)*std::pow(x[i+1]-x[i],2)/dx;
    }
    const double work=h*(left*x.front()-right*x.back());
    check(std::abs(change-h*(left-right))<2.e-14,"viscous impulse imbalance");
    check(std::abs(energy+timeLoss+wallLoss-work)<1.e-17,"viscous end work imbalance");
}

void network(bool gradient=false) {
    auto cfg=config();
    if(gradient) {
        cfg["solver"].remove("couplingElasticViscoPorts");
        cfg["network"][0]["viscoelastic_boundary"]="interior_gradient";
    }
    CoupledNetwork net(cfg);
    const auto init=net.committedFields().front();
    wall(init,0.);
    const std::array rest{PortCommand{1,Control::pressure,6000.},PortCommand{2,Control::pressure,6000.}};
    for(int k=0;k<80;++k) {
        net.trialStep(.4*net.maxDt(),rest);net.commit();
    }
    const auto still=net.committedFields().front();
    for(int i=0;i<20;++i)
        check(std::abs(still.viscoelasticPressurePa[i]-6000.)<1.e-7 &&
              std::abs(still.flow[i])<1.e-15,"accelerated at constant pressure");
    const auto start=net.checkpointCommitted();
    const double h=.4*net.maxDt();
    const std::array commands{PortCommand{1,Control::outflow,-3.e-5},PortCommand{2,Control::outflow,0.}};
    const auto result=net.trialStep(h,commands);
    const auto trial=net.trialFields().front();
    wall(trial,h);
    check(std::abs(result.volumeResidual)<1.e-17&&trial.previousArea==still.area&&
          trial.viscoelasticPressurePa[0]>6200.,"missing inlet pulse");
    net.rollback();
    check(net.checkpointCommitted()==start && net.committedFields().front().viscoelasticPressurePa==
          still.viscoelasticPressurePa,"history rollback");
    const auto w=net.trialWindow(1.25*h,commands,.4);
    check(w.substeps==2,"macro window");
    const auto two=net.trialFields().front();
    wall(two,1.25*h-h);
    check(two.previousArea==trial.area,"previous area did not advance within window");
    net.commit();
    CoupledNetwork replay(cfg);
    replay.restoreCommitted(net.checkpointCommitted());
    check(replay.committedFields().front().viscoelasticPressurePa==two.viscoelasticPressurePa,
          "restart did not restore last substep pressure");
}

void branchDirection() {
    // Unequal daughter areas, nonzero junction losses and independently
    // perturbed end gradients. The viscous offsets enter each head row.
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: .004, sigma: .5}
solver: {Period: 1., Ccfl: .7}
network:
  - {label: root, sn: 1, tn: 2, R0: .004, inlet: external, R_distal: 1.e6}
  - {label: branchA, sn: 2, tn: 3, R0: .003, outletType: external, R_proximal: 2.e6}
  - {label: branchB, sn: 2, tn: 4, R0: .0027, outletType: external, R_proximal: 3.e6}
)");
    for(auto v:cfg["network"]) {
        v["E"]=600000.;v["hR"]=.1;v["Pd"]=6000.;v["M"]=8;v["L"]=.08;
        v["viscoelastic_model"]="kelvin_voigt";v["phi_visco"]=3000.;
        v["viscoelastic_boundary"]="interior_gradient";
    }
    CoupledNetwork net(cfg);
    if(!net.supportsFixedFields())return;
    const auto saved=net.checkpointCommitted();
    const auto layout=net.cellResidualLayout();
    auto fields=layout.toFixedFields(net.committedCellState());
    const auto n=fields.size()/2;
    Vector dx(2*n),p{6070.,5990.,5980.},dp{1.,-2.,.5};
    for(std::size_t i=0;i<n;++i){
        const double k=double(i%8);
        fields[i]*=1.+.0001*k+.000019*k*k;
        fields[i+n]=fields[i]*(.002+.0003*k+.000018*k*k);
        dx[i]=fields[i]*.0001*std::cos(.9*i);
        dx[i+n]=fields[i]*.0004*std::sin(.7*i);
    }
    const double h=.2*net.maxDt(),eps=1.e-4;
    const auto map=net.fixedFieldStep(h,fields,p,dx,dp,.7);
    auto shifted=[&](double t) {
        auto y=fields,r=p;
        for(std::size_t i=0;i<y.size();++i)y[i]+=t*dx[i];
        for(std::size_t i=0;i<r.size();++i)r[i]+=t*dp[i];
        return net.fixedFieldStep(h,y,r,Vector(2*n),Vector(p.size()),.7);
    };
    const auto plus=shifted(eps),minus=shifted(-eps);
    double worst=0.;
    for(std::size_t i=0;i<2*n;++i){
        const double fd=(plus.state[i]-minus.state[i])/(2.*eps);
        const double err=std::abs(fd-map.stateDirection[i]);
        const double scale=std::max(1.e-9,std::abs(fd));
        worst=std::max(worst,err/scale);
    }
    std::cout<<"branch worst scaled tangent error "<<worst<<'\n';
    check(worst<1.e-5,"viscous junction tangent");
    check(!net.hasTrial() && net.checkpointCommitted()==saved,"directional stencil mutated state");
    const auto initial=layout.toFixedFields(net.committedCellState());
    const auto first=net.fixedFieldStep(h,initial,p,Vector(2*n),Vector(p.size()),.7);
    net.acceptFixedFieldStep(h,first.state,p,.7);
    check(net.committedCellState()==layout.fromFixedFields(first.state),"multi-vessel acceptance order");
    auto commands=[&](double t){
        return std::array{PortCommand{1,Control::pressure,p[0]+t*dp[0]},
                          PortCommand{3,Control::pressure,p[1]+t*dp[1]},
                          PortCommand{4,Control::pressure,p[2]+t*dp[2]}};
    };
    const auto step=net.trialWindowLinearized(4.*h,commands(0.),.6);
    check(step.substeps>1 && step.outwardVolumeJacobian.size()==3,"missing viscous branch window tangent");
    const auto hi=net.trialWindow(4.*h,commands(eps),.6);
    const auto lo=net.trialWindow(4.*h,commands(-eps),.6);
    for(int j=0;j<3;++j) {
        double tangent=0.;
        for(int i=0;i<3;++i)tangent+=step.outwardVolumeJacobian[j][i]*dp[i];
        const double fd=(hi.ports[j].outwardVolume-lo.ports[j].outwardVolume)/(2.*eps);
        check(std::abs(tangent-fd)<1.e-18+2.e-5*std::abs(fd),"viscous branch window tangent");
    }
    net.rollback();
}

void invalidInputs() {
    const auto reject=[](auto change) {
        auto cfg=config();
        change(cfg,cfg["network"][0]);
        bool threw=false;
        try{CoupledNetwork net(cfg);}catch(const std::invalid_argument&){threw=true;}
        check(threw,"accepted incompatible wall configuration");
    };
    reject([](auto c,auto){c["solver"].remove("couplingElasticViscoPorts");});
    reject([](auto c,auto){c["blood"]["sigma"]=.45;});
    reject([](auto,auto v){v.remove("E");});
    reject([](auto,auto v){v.remove("h0");});
    reject([](auto,auto v){v.remove("phi_visco");});
    reject([](auto,auto v){v["viscoelastic"]=false;});
    reject([](auto,auto v){v["wellBalancedArtery"]=false;});
    reject([](auto,auto v){v["viscoelastic_model"]="kv";});
    reject([](auto,auto v){v["viscoelastic_boundary"]="unknown";});
    reject([](auto,auto v){v.remove("viscoelastic_model");v["viscoelastic_boundary"]="interior_gradient";});
    reject([](auto,auto v){v["M"]=1;});
    for(auto token:{"-1",".nan",".inf","broken","0"})
        reject([=](auto,auto v){v["phi_visco"]=token;});
    for(auto token:{"-1",".nan",".inf","broken"})
        reject([=](auto,auto v){v.remove("viscoelastic_model");v["phi_visco"]=token;});
}
} // namespace

int main() try {
    balance();
    cosine();
    endWork();
    network();
    network(true);
    branchDirection();
    invalidInputs();
    std::cout<<"Kelvin-Voigt checks passed\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
