#include "eoncardio1d/Dissection.hpp"
#include "eoncardio1d/DissectionFriction.hpp"
#include "eoncardio1d/ShockTube.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace eon::cardio1d::dissection;
namespace {
constexpr double rho = 1060.;
const Material base{{2.1e-4,1.4e-4},{7.e4,5.5e4},{8.e3,8.e3},4.e-9};
void check(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

void near(double a, double b, double tol, const char* why) {
    if (!(std::abs(a-b)<=tol)) {
        std::cerr << std::setprecision(17) << a << " vs " << b << " tolerance " << tol << '\n';
        throw std::runtime_error(why);
    }
}

template<class F> void rejects(F f, const char* why) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error(why);
}

Segment uniform(int n, const Material& m) {
    std::vector<double> x;
    for (int i=0; i<=n; ++i) x.push_back(.24*i/n);
    return {Grid(x,x),std::vector<Material>(n,m),rho,{}};
}

void pairing() {
    std::vector<double> x{0.,.02,.06,.13,.2}, y=x;
    Grid g(x,y);
    near(g.center(2),.095,1.e-16,"nonuniform grid center");
    y[2] = std::nextafter(x[2],1.);
    rejects([&] { Grid bad(x,y); },"one-ulp mismatch accepted");
    y.pop_back();
    rejects([&] { Grid bad(x,y); },"unequal mesh sizes accepted");
    std::reverse(x.begin(),x.end());
    rejects([&] { Grid bad(x,x); },"reversed mesh accepted");
}

void walls() {
    auto m = base;
    m.wall = Wall::linear;
    const auto c = m.compliance = septalCompliance(m.a0,m.beta,{.6,.9});
    const Pair a{2.2e-4,1.36e-4};
    auto r = response(m,a);
    for (int i=0; i<2; ++i) {
        const double efw = m.beta[i]/(2.*m.a0[i]);
        const double enat = efw/(1.+efw*c);
        const double other = r.p[1-i]-8000.;
        near(r.p[i]-8000.,enat*(a[i]-m.a0[i]+c*other),4.e-11,"passive septal pressure residual");
    }
    near(r.freeArea[0]+r.freeArea[1],a[0]+a[1],1.e-19,"spurious stored flap blood");
    for (auto law : {Wall::linear,Wall::squareRoot}) {
        m.wall = law;
        for (double scale : {.0,.01,1.,10.}) {
            m.compliance = scale*c;
            const Trace trace{{8600.,8200.},{2.e-5,-5.e-6}};
            const auto s = state(m,trace);
            r = response(m,s.a);
            near(r.shift,m.compliance*400.,1.e-17,"flap shift");
            near(r.stiffness[0][1],r.stiffness[1][0],0.,"nonreciprocal compliance");
            for (int i=0; i<2; ++i) {
                near(r.p[i],trace.p[i],1.e-9,"coupled pressure round trip");
                auto up = s.a, down = s.a;
                const double h = s.a[i]*1.e-5;
                up[i] += h;
                down[i] -= h;
                for (int j=0; j<2; ++j) {
                    const double fd = (response(m,up).p[j]-response(m,down).p[j])/(2.*h);
                    near(fd,r.stiffness[j][i],.15,"pressure tangent including off-diagonal");
                }
            }
        }
    }
    m = base;
    m.compliance = 0.;
    const Trace trace{{8600.,8200.},{2.e-5,-5.e-6}};
    const auto s = state(m,trace);
    const auto f = momentumFlux(m,trace,rho);
    for (int i=0; i<2; ++i) {
        const eon::cardio1d::shockfv::Law native{m.a0[i],m.beta[i],m.reference[i],rho};
        near(f[i],native.flux({s.a[i],s.q[i]}).q,2.e-17,"uncoupled arterial flux");
        near(native.p(s.a[i]),trace.p[i],1.e-10,"uncoupled arterial pressure");
    }
    rejects([&] { state(base,{{9.e4,8.e3},{}}); },"flap-induced collapse accepted");
    rejects([&] { response(m,{0.,.1}); },"zero area accepted");
    rejects([&] { speedBound(base,{{8000.,8000.},{.003,0.}},rho); },"supercritical endpoint");
    rejects([&] { septalCompliance(m.a0,m.beta,{0.,0.}); },"zero stiffness");
}

void paths() {
    auto l = base, r = base;
    r.a0 = {1.65e-4,1.52e-4};
    r.beta = {73000.,47500.};
    r.reference = {8100.,7900.};
    r.compliance *= 1.8;
    const Pair p{9700.,9050.}, q{10800.,8500.};
    for (auto law : {Wall::linear,Wall::squareRoot}) {
        l.wall = r.wall = law;
        const auto path = pressurePath(l,p,r,q,rho);
        const auto reverse = pressurePath(r,q,l,p,rho);
        const auto left = momentumFlux(l,{p,{}},rho), right = momentumFlux(r,{q,{}},rho);
        near(path.nonconservative[0]+path.nonconservative[1],0.,0.,"cross forces");
        check(std::abs(path.nonconservative[0])>1.e-7,"missing nonconservative path");
        // Independent composite Simpson integral of A_i dp_i (no flux splitting).
        Pair force{};
        constexpr int n = 200;
        for (int j=0; j<=n; ++j) {
            const double x = double(j)/n;
            const double weight = (j==0 || j==n ? 1. : (j%2 ? 4. : 2.))/(3.*n);
            const double gap = (1.-x)*(p[0]-p[1])+x*(q[0]-q[1]);
            for (int i=0; i<2; ++i) {
                const double z = ((1.-x)*(p[i]-l.reference[i])+x*(q[i]-r.reference[i]))*
                                ((1.-x)/l.beta[i]+x/r.beta[i]);
                const double b = ((1.-x)*l.a0[i]+x*r.a0[i])*
                                 (law==Wall::linear ? 1.+2.*z : (1.+z)*(1.+z));
                const double a = b + (i==0 ? 1. : -1.)*gap*((1.-x)*l.compliance+x*r.compliance);
                force[i] += weight*a*(q[i]-p[i])/rho;
            }
        }
        for (int i=0; i<2; ++i) {
            near(path.conservative[i],right[i]-left[i],2.e-17,"pressure flux difference");
            near(path.conservative[i]+path.nonconservative[i]-path.geometry[i],
                 force[i],2.e-17,"flux, nonconservative and geometry identity");
            near(path.force()[i],force[i],2.e-17,"path integral");
            near(reverse.force()[i],-force[i],2.e-17,"orientation");
        }
        const auto jump = pressurePath(l,p,l,q,rho);
        for (int i=0; i<2; ++i) {
            near(jump.geometry[i],0.,2.e-17,"homogeneous spurious source");
            near(jump.dynamicArea[i],state(l,{q,{}}).a[i]-state(l,{p,{}}).a[i],
                 2.e-19,"homogeneous dynamic jump");
        }
        const auto fixed = pressurePath(l,p,r,p,rho);
        for (int i=0; i<2; ++i) {
            near(fixed.force()[i],0.,0.,"material equilibrium pressure force");
            near(fixed.dynamicArea[i],0.,0.,"stationary jump diffusion");
            check(std::abs(fixed.geometry[i])>1.e-6,"missing geometry source");
        }
    }
}

void smoothOperator() {
    const MaterialGradient grad{{-2.4e-4,3.8e-4},{85000.,-90000.},{1600.,-2000.},2.e-8};
    const Pair ax{3.e-5,-2.e-4}, qx{-4.e-6,2.e-5};
    constexpr double h = 1.e-6;
    for (auto law : {Wall::squareRoot,Wall::linear}) {
        auto m = base;
        m.wall = law;
        const auto u = state(m,{{9600.,8700.},{3.e-5,-2.e-5}});
        const auto op = linearize(m,u,rho,grad);
        const auto offset = [&](double dx, MaterialGradient g, Pair a, Pair q) {
            auto material = m;
            auto v = u;
            for (int i=0; i<2; ++i) {
                material.a0[i] += dx*g.a0[i];
                material.beta[i] += dx*g.beta[i];
                material.reference[i] += dx*g.reference[i];
                v.a[i] += dx*a[i];
                v.q[i] += dx*q[i];
            }
            material.compliance += dx*g.compliance;
            const auto p = response(material,v.a).p;
            return std::pair(momentumFlux(material,{p,v.q},rho),p);
        };
        for (int i=0; i<2; ++i) {
            const auto fd = [&](MaterialGradient g, Pair a, Pair q) {
                return (offset(h,g,a,q).first[i]-offset(-h,g,a,q).first[i])/(2.*h);
            };
            near(fd(grad,{},{}),op.fluxMaterial[i],2.e-10,"explicit material flux derivative");
            for (int j=0; j<2; ++j) {
                Pair diff{};
                diff[j] = 1.e-4;
                near(fd({},diff,{}),op.fluxArea[i][j]*1.e-4,2.e-10,"conservative area Jacobian");
                near(fd({},{},diff),(i==j ? op.fluxFlow[i]*1.e-4 : 0.),2.e-10,"flux Q derivative");
            }
            const auto right = offset(h,grad,ax,qx), left = offset(-h,grad,ax,qx);
            const double px = (right.second[i]-left.second[i])/(2.*h);
            const double velocity = u.q[i]/u.a[i];
            const double unsplit = 2.*velocity*qx[i]-velocity*velocity*ax[i]+u.a[i]*px/rho;
            double split = (right.first[i]-left.first[i])/(2.*h)-op.source[i];
            for (int j=0; j<2; ++j) split += op.crossArea[i][j]*ax[j];
            near(split,unsplit,2.e-10,"full pressure-gradient chain rule");
            check(std::abs(op.source[i])>1.e-6,"missing geometric source");
        }
    }
}

void balanceAndSources() {
    std::vector<double> x{0.,.017,.048,.071,.08,.12};
    Segment seg{Grid(x,x),std::vector<Material>(x.size()-1,base),rho,{1.e-4,2.e-4}};
    std::vector<State> u;
    for (std::size_t j=0; j<seg.grid.size(); ++j) {
        auto& m = seg.material[j];
        m.a0[0] *= 1.+.1*j;
        m.reference[1] -= 50.*j;
        m.beta[1] *= 1.-.06*j;
        m.compliance *= 1.+.15*j;
        u.push_back(state(m,{{9100.,8300.},{}}));
    }
    const auto rest = u;
    for (int k=0; k<80; ++k) advance(seg,u,0.,.01,.4);
    for (std::size_t j=0; j<u.size(); ++j)
        for (int i=0; i<2; ++i) {
            near(u[j].a[i],rest[j].a[i],1.e-17,"moving material equilibrium");
            near(u[j].q[i],0.,2.e-16,"spurious discharge at rest");
        }

    // With A_T spatially constant, a nonzero gradient of A_F drives Q_T.
    // A single-lumen Riemann solver with an exchange source cannot pass this.
    auto grid = uniform(7,base);
    u.assign(7,{base.a0,{}});
    constexpr double gradient = 1.e-6;
    for (int j=0; j<7; ++j) u[j].a[1] += (j-3)*gradient*grid.grid.dx(j);
    const double cross = response(base,base.a0).stiffness[0][1];
    const double expected = -base.a0[0]*cross*gradient/rho;
    near(evaluate(grid,u,{}).rhs[3].q[0],expected,1.e-6*std::abs(expected),
         "off-diagonal spatial pressure gradient");

    grid = uniform(5,base);
    grid.periodic = true;
    grid.tears = {{"entry",2,2.e7,2.e12}};
    grid.energyAudit = true;
    grid.drag = {1.e-4,2.e-4};
    for (const double gap : {-450.,0.,450.}) {
        const auto piece = state(base,{{8000.+gap,8000.},{2.e-5,-1.e-5}});
        u.assign(5,piece);
        const auto rates = evaluate(grid,u,{});
        const double q = rates.transfer[0], d = grid.grid.dx(2);
        near(2.e7*q+2.e12*q*std::abs(q),gap,1.e-9,"tear pressure loss");
        check(q*gap>=0.,"active tear");
        const int donor = q>=0. ? 0 : 1;
        for (int i=0; i<2; ++i) {
            const double source = (i==0 ? -q : q)/d;
            near(rates.rhs[2].a[i],source,1.e-18,"signed exchange source");
            near(rates.rhs[2].q[i],source*piece.q[donor]/piece.a[donor]-
                 grid.drag[i]*piece.q[i]/piece.a[i],1.e-16,"donor momentum and wall drag");
        }
        const auto before = volume(grid.grid,u);
        const auto step = advance(grid,u,0.,1.,.4);
        const auto after = volume(grid.grid,u);
        check(step.energy.has_value(),"missing cell energy budget");
        const auto& budget=*step.energy;
        near(budget.work,0.,0.,"periodic boundary work");
        auto predictor=piece;
        for (int i=0; i<2; ++i) {
            predictor.a[i]+=step.dt*rates.rhs[2].a[i];
            predictor.q[i]+=step.dt*rates.rhs[2].q[i];
        }
        double hydraulic=0., mixing=0.;
        for (const auto& v : {piece,predictor}) {
            const auto p=response(base,v.a).p;
            const double x=grid.tears[0].flow(p[0]-p[1]), du=v.q[0]/v.a[0]-v.q[1]/v.a[1];
            hydraulic+=.5*step.dt*(2.e7+2.e12*std::abs(x))*x*x;
            mixing+=.25*step.dt*rho*std::abs(x)*du*du;
        }
        near(budget.cellHydraulic,hydraulic,2.e-18,"exchange hydraulic loss");
        near(budget.mixing,mixing,1.e-20,"exchange kinetic mixing loss");
        near(after[0]-before[0],-step.transferVolume[0],1.e-19,"true-lumen balance");
        near(after[1]-before[1],step.transferVolume[0],1.e-19,"false-lumen balance");
        near(step.directionalVolume[0][0]-step.directionalVolume[0][1],step.transferVolume[0],
             1.e-22,"directional exchange quadrature");
    }
    grid.tears.push_back({"entry",0,1.e7});
    rejects([&] { evaluate(grid,u,{}); },"duplicate opening id");
}

void variableDrag() {
    auto seg=uniform(5,base);
    seg.periodic=true;
    const auto piece=state(base,{{8000.,8000.},{1.2e-5,-1.e-5}});
    const std::vector<State> u(5,piece);
    seg.drag={1.e-4,2.e-4};
    const auto full=evaluate(seg,u,{});
    seg.cellDrag[1]={3.e-4,1.e-4,6.e-4,1.,1.9e-4};
    const auto field=evaluate(seg,u,{});
    check(field.stepLimit<full.stepLimit,"local drag omitted from time step");
    for (std::size_t j=0; j<u.size(); ++j) {
        near(field.rhs[j].q[0],full.rhs[j].q[0],0.,"other lumen drag changed");
        near(field.rhs[j].q[1],-seg.cellDrag[1][j]*piece.q[1]/piece.a[1],1.e-16,
             "local drag was not applied to the correct cell");
    }
    seg.cellDrag[1][1]=-1.;
    rejects([&]{ evaluate(seg,u,{}); },"negative cell coefficient");
    seg.cellDrag[1]={0.};
    rejects([&]{ evaluate(seg,u,{}); },"short coefficient array");
    seg.cellDrag[1].assign(u.size(),1.e-4);
    seg.drag={};
    rejects([&]{ ZielkeFriction wall(seg,u,.004); },"Zielke with extra cell drag");
}

void boundary() {
    const Trace rest{{8000.,8000.},{}};
    auto m = base;
    m.a0 = {.0002,.0002};
    m.beta = {60000.,60000.};
    const double cf = 2.*m.a0[0]/m.beta[0];
    for (double parity : {1.,-1.}) {
        const double compliance = cf+(1.-parity)*m.compliance;
        const double speed = std::sqrt(m.a0[0]/(rho*compliance));
        const std::array<Boundary,2> p{{{Kind::pressure,8100.},{Kind::pressure,8000.+100.*parity}}};
        for (bool left : {true,false}) {
            auto b = boundaryTrace(m,rest,rho,p,left);
            near(b.q[0],(left ? 1. : -1.)*100.*compliance*speed,2.e-19,"incoming acoustic admittance");
            near(b.q[1],parity*b.q[0],2.e-19,"endpoint modal coupling");
        }
    }
    const Trace moving{{8100.,7990.},{2.5e-5,-.5e-5}};
    for (bool left : {true,false}) {
        const std::array<Boundary,2> data{{{Kind::resistance,8000.,1.e7},{Kind::flow,0.}}};
        const auto v = boundaryTrace(base,moving,rho,data,left);
        near(v.p[0]-8000.,(left ? -1. : 1.)*1.e7*v.q[0],1.e-10,"resistive boundary");
        near(v.q[1],0.,0.,"blind end");
    }
    auto seg = uniform(8,base);
    auto u = std::vector<State>(8,state(base,rest));
    const auto fail = [](double t) {
        Ends b;
        if (t>0.) b.left[0] = {Kind::pressure,-1.e6};
        return b;
    };
    rejects([&] { advance(seg,u,0.,1.,.4,fail); },"accepted collapsed end");
    for (auto& v : u) check(v.a==base.a0 && v.q==Pair{},"rejected trial mutated state");
}

// Uniform flow released from a steady pressure gradient. The independent
// radial diffusion solution involves zeros of J0, not the J2 memory poles.
void frictionDecay() {
    constexpr double nu=4.e-6, mu=rho*nu, end=.12;
    constexpr Pair radius{.002,.003}, initial{.12,-.08};
    constexpr double roots[]{2.404825557695773,5.520078110286311,8.653727912911013,
        11.791534439014281,14.930917708487787,18.071063967910924,
        21.21163662987926,24.352471530749302,27.493479132040253};
    auto m=base;
    for (int i=0; i<2; ++i) m.a0[i]=std::numbers::pi*radius[i]*radius[i];
    auto seg=uniform(1,m);
    seg.periodic=true;
    std::vector<State> start{{m.a0,{initial[0]*m.a0[0],initial[1]*m.a0[1]}}};
    seg.energyAudit=true;
    double prev=1., prevEnergy=1.;
    for (int n : {16,32,64,128,256,512}) {
        auto u=start;
        ZielkeFriction wall(seg,u,mu);
        const double dt=end/n;
        double time=0., error=0., dissipated=0.;
        for (int j=0; j<n; ++j) {
            const auto step=advance(seg,u,time,dt,.42,{},&wall);
            const double accepted=step.dt;
            const auto& e=step.energy.value();
            near(e.work,0.,0.,"unforced decay work");
            near(e.freeWall+e.flap,0.,0.,"storage in fixed area");
            check(e.losses()>0. && e.kinetic<0. && e.memory<0.,"incorrect decay energy signs");
            error+=std::abs(e.remainder());
            dissipated+=e.losses();
            check(accepted<=dt && (time+accepted)-time==accepted,"inconsistent decay clock");
            near(accepted,dt,2.e-17,"unexpected decay time step");
            time+=accepted;
        }
        std::cout << "decay energy " << n << " absolute remainder/loss " << error/dissipated << '\n';
        check(error/dissipated<prevEnergy*.48,"decay energy not converging");
        prevEnergy=error/dissipated;
        double err=0., flowErr=0.;
        for (int i=0; i<2; ++i) {
            const double t=nu*end/(radius[i]*radius[i]);
            double q=0., g=0.;
            for (double root : roots) {
                const double b=root*root, w=std::exp(-b*t)/b;
                q+=32.*w/b;
                g+=16.*w;
            }
            near(u[0].a[i],m.a0[i],0.,"friction changed volume");
            flowErr=std::max(flowErr,std::abs(u[0].q[i]/start[0].q[i]-q));
            err=std::max(err,std::abs(wall.wallShear(0,i,u[0])*radius[i]/(initial[i]*mu)-g));
        }
        std::cout << "Zielke decay " << n << " normalized errors Q " << flowErr << " WSS " << err << '\n';
        check(flowErr<.16/(n*n) && err<prev*.4,"unsteady friction refinement");
        prev=err;
    }
    check(prev<2.e-5,"decay accuracy");
    // The failed Euler trial has already evaluated wall friction. It must
    // affect neither the accepted velocity nor a later accepted history.
    auto u=start, control=u;
    ZielkeFriction wall(seg,u,mu), saved=wall;
    const auto fail=[](double t) {
        if (t>0.) throw std::domain_error("deliberate failed predictor");
        return Ends{};
    };
    rejects([&]{ advance(seg,u,0.,.001,.42,fail,&wall); },"accepted invalid predictor");
    check(u[0].q==control[0].q && u[0].a==control[0].a,"rejected wall trial changed flow");
    for (int j=0; j<4; ++j) {
        advance(seg,u,j*.001,.001,.42,{},&wall);
        advance(seg,control,j*.001,.001,.42,{},&saved);
        for (int i=0; i<2; ++i) {
            near(u[0].q[i],control[0].q[i],0.,"rejected trial changed wall damping");
            near(wall.wallShear(0,i,u[0]),saved.wallShear(0,i,control[0]),0.,"wall rollback");
        }
    }
    rejects([&]{ ZielkeFriction bad(seg,u,0.); },"zero viscosity");
    rejects([&]{ wall.apply(seg,u,control,.001,wall); },"accepted aliased history");
    seg.drag[0]=1.e-7;
    rejects([&]{ advance(seg,u,0.,.001,.42,{},&wall); },"double-counted quasi-steady drag");
}

// Manufacture the free momentum increment for a prescribed affine velocity.
// The end area changes, while the relaxation time uses the reference area.
void sectionFriction() {
    namespace wm=eon::cardio1d::womersley;
    constexpr double nu=4.e-6, mu=nu*rho, r=.002, chi=1.7, eta=1.13;
    constexpr double rate=36., weight=1.5, dt=.003, u0=.09, du=-.12;
    constexpr wm::Node mode[]{{rate,weight}};
    const wm::WallSpectrum section(chi,eta,mode);
    const wm::WallSpectrum spectra[]{section,wm::circularWall};
    auto m=base;
    m.a0[0]=std::numbers::pi*r*r;
    auto seg=uniform(1,m);
    seg.periodic=true;
    const std::vector<State> start{{m.a0,{m.a0[0]*u0,0.}}};
    rejects([&]{ ZielkeFriction bad(seg,start,mu,2,std::span(spectra,1)); },"wrong wall field size");
    ZielkeFriction wall(seg,start,mu,2,spectra), next=wall;
    near(wall.stepLimit(seg,start),r*r/(8.*chi*nu),1.e-15,"section damping limit");
    near(wall.wallShear(0,0,start[0]),mu*4.*chi*u0/(eta*r),1.e-14,"perimeter scaling");
    const double x=dt*nu*rate/(r*r), lag=(1.-std::exp(-x))/x;
    const double mean=4.*chi*(u0+.5*du)+weight*du*(1.-lag)/x;
    const double end=4.*chi*(u0+du)+weight*du*lag;
    auto trial=start;
    trial[0].a[0]*=1.003;
    trial[0].q[0]=trial[0].a[0]*(u0+du)+2.*std::numbers::pi*nu*dt*mean;
    const auto free=trial;
    wall.apply(seg,start,trial,dt,next);
    near(trial[0].q[0]/trial[0].a[0],u0+du,3.e-16,"section ramp impulse");
    near(next.wallShear(0,0,trial[0]),mu*end/(eta*r*std::sqrt(1.003)),1.e-14,"section ramp WSS");
    near(next.wallShear(0,1,trial[0]),0.,0.,"other lane history");
    EnergyBudget audit;
    wall.addEnergy(audit,seg,start,trial,dt,next);
    const double length=seg.grid.dx(0);
    const double endMode=u0+du*(1.-lag);
    near(audit.memory,std::numbers::pi*mu*length*weight*dt/x*(endMode*endMode-u0*u0),
         2.e-18,"stored shear energy");
    // Independent Simpson integration of the signed ramp through U=0.
    double dissipation=0.;
    for (int j=0; j<=512; ++j) {
        const double t=j/512., velocity=u0+du*t, lagged=du*(1.-std::exp(-x*t))/x;
        const int factor=j==0 || j==512 ? 1 : (j%2 ? 4 : 2);
        dissipation+=factor*(4.*chi*velocity*velocity+weight*lagged*lagged);
    }
    near(audit.friction,2.*std::numbers::pi*mu*length*dt*dissipation/(3.*512.),
         2.e-18,"dissipation of a reversing shear ramp");
    auto invalid=free;
    invalid[0].a[1]=0.;
    rejects([&]{ wall.apply(seg,start,invalid,dt,next); },"collapsed second lane");
    invalid=free;
    wall.apply(seg,start,invalid,dt,next);
    near(next.wallShear(0,0,invalid[0]),mu*end/(eta*r*std::sqrt(1.003)),1.e-14,"section retry");
    invalid=free;
    rejects([&]{ wall.apply(seg,start,invalid,.08,next); },"section steady damping limit ignored");
    ZielkeFriction other(seg,start,mu);
    rejects([&]{ wall.apply(seg,start,invalid,dt,other); },"mixed trial kernels");
}

// Common and differential mode of two identical, linearly compliant lumens.
// Reference is the small-amplitude solution of the continuum equations.
double waveError(int n, double parity) {
    constexpr double a = .0002, beta = 60000., amplitude = 1.e-5*a, length = .24;
    const Material m{{a,a},{beta,beta},{8000.,8000.},4.e-9,Wall::linear};
    const double speed = std::sqrt(a/rho/(2.*a/beta+(1.-parity)*m.compliance));
    auto seg = uniform(n,m);
    seg.periodic = true;
    std::vector<State> u;
    const auto perturb = [&](double x) { return amplitude*std::sin(2.*std::numbers::pi*x/length); };
    for (int j=0; j<n; ++j) {
        const double d = perturb(seg.grid.center(j));
        u.push_back({{a+d,a+parity*d},{speed*d,speed*parity*d}});
    }
    const double end = .32*length/speed;
    for (double t=0.; t<end;) t += advance(seg,u,t,end-t,.4).dt;
    double err = 0.;
    for (int j=0; j<n; ++j) {
        const double d = perturb(seg.grid.center(j)-speed*end);
        err += std::abs(u[j].a[0]-a-d)+std::abs(u[j].a[1]-a-parity*d);
    }
    return err/(2.*n*amplitude);
}
} // namespace

int main() try {
    pairing();
    walls();
    paths();
    smoothOperator();
    balanceAndSources();
    variableDrag();
    boundary();
    frictionDecay();
    sectionFriction();
    for (double parity : {1.,-1.}) {
        const auto a = waveError(32,parity), b = waveError(64,parity), c = waveError(128,parity);
        std::cout << "parity=" << parity << " normalized area L1 32/64/128: " << a << ' ' << b << ' ' << c << '\n';
        check(a>2.8*b && b>2.8*c && c<.002,"dual-mode wave refinement");
    }
    std::cout << "PASS paired dissection constitutive, path, source, balance, boundary and wave tests\n";
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
