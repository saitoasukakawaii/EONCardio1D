#include "VesselPlan.h"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace wm = eon::cardio1d::womersley;
constexpr double pi=std::numbers::pi;

static void check(bool condition,const char* what) {
    if (!condition) throw std::runtime_error(what);
}

static void near(double actual,double expected,double tol,const char* what) {
    if (!(std::abs(actual-expected)<=tol)) {
        std::cerr << what << " actual=" << actual << " expected=" << expected << '\n';
        throw std::runtime_error(what);
    }
}

static void wallTransfer() {
    // Independent complex reference z I1(z)/I2(z), z = sqrt(i)*alpha.
    // Evaluate signed shear at peak U and at zero flow one quarter-cycle later.
    struct Reference { double alpha, real, imag; };
    const Reference cases[]={
        {1.,4.0034680084570775,0.16655108358121626},
        {5.,5.2894238116597645,3.1745214602309932},
        {15.66,12.657789757344267,10.980782090736682},
        {40.,29.817405824176365,28.249942033863856},
        {100.,72.22393563960011,70.69723162019658},
        {300.,213.636453745901,212.12759407762493},
        {1000.,708.608107011018,707.105453485587}
    };
    double worst=0., maxPhase=0., worstDriven=0.;
    for (const auto& r:cases) {
        wm::History peak, crossing;
        for (std::size_t j=0;j<wm::poles.size();++j) {
            const double y=r.alpha*r.alpha/wm::poles[j];
            peak.velocity[j]=1./(1.+y*y);
            crossing.velocity[j]=y/(1.+y*y);
        }
        const double real=peak.shearVelocity(1.), imag=-crossing.shearVelocity(0.);
        check(real>4. && imag>0.,"signed oscillatory WSS");
        const double error=std::hypot(real-r.real,imag-r.imag)/std::hypot(r.real,r.imag);
        check(error<(r.alpha<=40. ? 1.e-8 : 1.5e-4),"Bessel wall transfer");
        worst=std::max(worst,error);
        maxPhase=std::max(maxPhase,std::abs(std::atan2(imag,real)-std::atan2(r.imag,r.real)));
        // Drive the local balance by the integrated pressure gradient of
        // the exact sinusoidal solution. No end velocity is prescribed.
        double previousError=1.;
        for (int count:{128,512,2048}) {
            const double angle=2.*pi/count;
            const double step=angle/(r.alpha*r.alpha);
            auto integral=[&](double phase) {
                return std::cos(phase)+2.*(r.real*std::sin(phase)+r.imag*std::cos(phase))
                       /(r.alpha*r.alpha);
            };
            wm::History h=peak;
            double u=1.,maxError=0.,work=0.;
            for (int k=1;k<=count;++k) {
                const double phase=angle*k;
                const double drive=integral(phase)-integral(angle*(k-1));
                const wm::WallStep wall(h,u,1.,0.,drive,step,2.*step);
                u+=drive-2.*step*wall.meanShearVelocity;
                h=wall.next;
                const double g=h.shearVelocity(u);
                const double target=r.real*std::cos(phase)-r.imag*std::sin(phase);
                maxError=std::max(maxError,std::abs(g-target)/std::hypot(r.real,r.imag));
                check(std::abs(u-std::cos(phase))<3.e-4,"forced flow error");
                work+=u*g;
            }
            check(work>0. && maxError<previousError,"forced wall dissipation or convergence");
            previousError=maxError;
        }
        worstDriven=std::max(worstDriven,previousError);
    }
    check(worstDriven<1.2e-4,"pressure-driven WSS error");
    std::cout << "max sampled complex gain error=" << worst
              << " phase error (deg)=" << maxPhase*180./pi
              << " driven WSS error=" << worstDriven << '\n';
    for (double u:{-0.5,0.,0.5}) {
        wm::History h;
        h.velocity.fill(u);
        near(h.shearVelocity(u),4.*u,1.e-14,"DC Poiseuille shear");
        for (double step:{1.e-16,1.e-8,1.e-4,0.125}) {
            // A constant pressure force exactly balancing steady drag.
            const wm::WallStep wall(h,u,1.,0.,8.*step*u,step,2.*step);
            near(wall.meanShearVelocity,4.*u,1.e-13,"balanced drag");
            near(wall.next.shearVelocity(u),4.*u,1.e-12,"equilibrium history");
        }
    }
}

// For fixed A, no driving force: construct the entire local update matrix
// in the norm U^2 + (A0/A) sum w_j v_j^2. Positive Cholesky pivots for
// I-M^T M verify contraction for every initial state at each sampled step.
static void dampingMatrix() {
    constexpr std::size_t n=wm::poles.size()+1;
    using Matrix=std::array<std::array<double,n>,n>;
    int samples=0;
    for (double ratio:{0.5,0.8,1.,1.2,2.}) for (int k=0;k<=40;++k) {
        const double step=0.125*ratio*std::pow(10.,-0.225*k);
        Matrix m{}, l{};
        for (std::size_t j=0;j<n;++j) {
            wm::History h;
            const double u=j==0 ? 1. : 0.;
            if (j) h.velocity[j-1]=std::sqrt(ratio/wm::weights[j-1]);
            const wm::WallStep wall(h,u,ratio,0.,0.,step,2.*step);
            m[0][j]=u-2.*step*wall.meanShearVelocity/ratio;
            for (std::size_t i=1;i<n;++i)
                m[i][j]=wall.next.velocity[i-1]*std::sqrt(wm::weights[i-1]/ratio);
        }
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j) {
            double v=i==j ? 1. : 0.;
            for (std::size_t r=0;r<n;++r) v-=m[r][i]*m[r][j];
            for (std::size_t r=0;r<j;++r) v-=l[i][r]*l[j][r];
            if (i==j) {
                check(v>0. && std::isfinite(v),"wall energy increased");
                l[i][j]=std::sqrt(v);
            } else l[i][j]=v/l[j][j];
        }
        ++samples;
    }
    std::cout << "contractive wall matrices=" << samples << '\n';
}

// Sudden removal of the pressure gradient driving a parabolic flow. Equal
// states at both ends cancel all interface flux differences. The reference
// uses the zeros b of J0, independent of the J2 approximation in the solver:
// U/U0=sum 32 exp(-b^2 theta)/b^4, R*tau/(mu*U0)=sum 16 exp(-b^2 theta)/b^2.
static void freeDecay() {
    const auto cfg=YAML::Load(R"(
blood: {rho: 1060., mu: 0.004}
solver: {momentum_profile: womersley}
network:
  - {label: narrow, sn: 1, tn: 2, L: 0.16, R0: 0.0001, h0: 0.00001, E: 600000, M: 1, gamma_profile: 9}
)");
    constexpr double exactU[]{0.4651354897379836,0.2253963467212037,
                              0.05309001590730214,0.002945845132313346};
    constexpr double exactG[]{1.354432239226181,0.6519636424132339,
                              0.1535148202034387,0.008518185109129679};
    constexpr double r=1.e-4,u0=0.2;
    double prevU=1.,prevG=1.;
    for (int div:{1,2,4,8,16,32,64}) {
        VesselPlan plan(cfg);
        Artery& v=*plan.data()[0];
        check(v.unsteadyWall(),"profile default must include unsteady drag");
        const double a=v.Aold[0], diffusion=r*r*v.rho/v.mu;
        v.U[0]=u0;
        v.Qold[0]=a*u0;
        auto& p=*v.womersley;
        p.history[0].velocity.fill(u0);
        p.variance[0]=p.history[0].variance();
        v.maxCharacteristicSpeed=u0+wm::speed(v.c[0],p.variance[0]);
        near(v.wallShearAt(0),4.*v.mu*u0/r,1.e-12,"initial wall shear");
        near(v.wallFrictionAt(0),-8.*pi*v.mu*u0/v.rho,1.e-16,"initial friction");
        near(v.getMinDtLocal()/diffusion,0.125,1.e-14,"narrow vessel bound");
        if (div==1) {
            bool needsHistory=false;
            try { v.get_WSS(v.Qold[0],a); }
            catch (const std::logic_error&) { needsHistory=true; }
            check(needsHistory,"unsteady WSS accepted a history-free evaluation");
            auto plug=YAML::Clone(cfg);
            plug["solver"]["momentum_profile"]="plug";
            VesselPlan ordinary(plug);
            bool needsWall=false;
            try { ordinary.data()[0]->wallStep(0,1.e-6,0.,a,0.,0.); }
            catch (const std::logic_error&) { needsWall=true; }
            check(needsWall,"plug flow accepted a Womersley wall update");
            TimeInfo startup{};
            startup.CFL=0.05;
            near(plan.timeStep(startup,false)/v.getMinDtLocal(),0.05,1.e-14,"startup CFL");
            bool rejected=false;
            try { v.wallStep(0,v.getMinDtLocal(),v.Qold[0],a,-0.1*a,0.); }
            catch (const std::domain_error&) { rejected=true; }
            check(rejected,"shrinking area escaped wall damping bound");
            near(v.wallShearAt(0),4.*v.mu*u0/r,1.e-12,"rejected wall step changed history");
        }
        const double dt=diffusion/(8.*div);
        double energy=u0*u0+p.variance[0],errU=0.,errG=0.;
        int sample=0;
        for (int k=1;k<=8*div;++k) {
            plan.advanceOneStepSerial(dt,[&] {
                v.A0Star=v.AMStar=a;
                v.Q0Star=v.QMStar=v.cellQl_hat[0];
            });
            const double newEnergy=v.U[0]*v.U[0]+p.variance[0];
            check(newEnergy<energy && v.U[0]>0. && v.wallShearAt(0)>0.,"free decay or spurious reversal");
            energy=newEnergy;
            near(v.Aold[0],a,1.e-22,"decay conservation");
            v.sampleDerived(dt);
            near(v.WSS[0],v.wallShearAt(0),1.e-12,"derived WSS");
            near(v.wallFrictionAt(0),-2.*pi*r*v.WSS[0]/v.rho,1.e-17,"wall force sign and units");
            if (k==(1<<sample)*div) {
                errU=std::max(errU,std::abs(v.U[0]/u0-exactU[sample]));
                errG=std::max(errG,std::abs(v.WSS[0]*r/(v.mu*u0)-exactG[sample]));
                ++sample;
            }
        }
        check(sample==4 && errU<0.33*prevU && errG<0.45*prevG,"free decay refinement");
        prevU=errU; prevG=errG;
        std::cout << "decay steps=" << 8*div << " max U/U0 error=" << errU
                  << " max R*WSS/(mu*U0) error=" << errG << '\n';
    }
    check(prevU<6.e-6 && prevG<3.6e-4,"free decay accuracy");
}

int main() try {
    wallTransfer();
    dampingMatrix();
    freeDecay();
    return 0;
} catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
