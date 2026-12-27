#include "eoncardio1d/DissectionNetwork.hpp"
#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>

using namespace eon::cardio1d::dissection;
namespace {
constexpr double rho=1060., area=2.e-4, beta=6.e4, base=8000., flap=4.e-9;
constexpr Material symmetric{{area,area},{beta,beta},{base,base},flap};
void check(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}
void near(double got, double expected, double tol, const char* why) {
    if (!(std::abs(got-expected)<=tol)) {
        std::cerr << std::setprecision(17) << got << " vs " << expected << " tolerance " << tol << '\n';
        throw std::runtime_error(why);
    }
}
template<class F> void rejects(F f, const char* why) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error(why);
}

Face pairFace(bool left, int a=10, int b=20) {
    Face f{true,left,symmetric,{{base,base},{}}};
    f.ports[0].node=a;
    f.ports[1].node=b;
    return f;
}
Face single(int id, double ratio=1., bool left=true) {
    auto f=pairFace(left,id);
    f.paired=false;
    f.material.a0[0]*=ratio;
    f.material.compliance=0.;
    f.interior.p[1]=0.;
    f.ports[1]={};
    return f;
}

// The incoming graph dQ=X dA is invariant under the full four-state
// quasilinear Jacobian, even for opposite, unequal base velocities.
void eigenSpace() {
    for (auto law : {Wall::linear,Wall::squareRoot}) for (bool left : {false,true}) {
        for (double c : {0.,1.e-17,flap,2.e-8}) {
            auto f=pairFace(left);
            const Material m{{2.5e-4,1.3e-4},{59000.,76000.},{7400.,8050.},c,law};
            f.material=m;
            const Trace v{{8620.,8240.},{3.5e-5,-2.1e-5}};
            f.interior=v;
            const auto a=state(m,v).a;
            const auto k=response(m,a).stiffness;
            const auto y=incomingAdmittance(m,v,rho,left);
            Matrix x{};
            for (int j=0;j<2;++j) {
                auto p=v.p, q=v.p;
                p[j]+=.01;
                q[j]-=.01;
                const auto l=characteristic(f,p,rho), r=characteristic(f,q,rho);
                for (int i=0;i<2;++i) {
                    near((l.q[i]-r.q[i])/.02,y[i][j],1.e-15,"characteristic derivative");
                    x[i][j]=y[i][0]*k[0][j]+y[i][1]*k[1][j];
                }
            }
            for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
                const double u=v.q[i]/a[i];
                const double lhs=x[i][0]*x[0][j]+x[i][1]*x[1][j]-2.*u*x[i][j];
                near(lhs,a[i]*k[i][j]/rho-(i==j ? u*u : 0.),2.e-12,"wave subspace identity");
            }
            check(f.sign()*(x[0][0]+x[1][1])>0. && x[0][0]*x[1][1]>x[0][1]*x[1][0],
                  "wrong incoming wave directions");
        }
        auto f=pairFace(left);
        f.material.wall=law;
        const auto y=incomingAdmittance(f.material,f.interior,rho,left);
        const double b=2.*area/beta, plus=std::sqrt(area*b/rho), minus=std::sqrt(area*(b+2.*flap)/rho);
        near(y[0][0],f.sign()*.5*(plus+minus),1.e-21,"common mode impedance");
        near(y[0][1],f.sign()*.5*(plus-minus),1.e-21,"differential mode impedance");
        // Symmetric forcing leaves the septum unloaded. Both paths then
        // have the same finite-amplitude Riemann invariant as a single artery.
        f.interior.q={1.e-5,1.e-5};
        const Pair dp{base+3600.,base+3600.};
        const auto common=characteristic(f,dp,rho);
        f.material.compliance=0.;
        const auto scalar=characteristic(f,dp,rho);
        near(common.q[0],scalar.q[0],1.e-11,"nonlinear common mode");
        near(common.q[0],common.q[1],1.e-18,"spurious antisymmetric flow");
        const auto repeated=incomingAdmittance(f.material,f.interior,rho,left);
        near(repeated[0][0],repeated[1][1],1.e-21,"coincident characteristics");
        near(repeated[0][1],0.,1.e-24,"locked flap cross term");
    }
}

// For a small incident pressure vector e_T, Y maps each travelling wave
// to its flow. A zero-volume junction satisfies (2Y+D)p=2Y e_T, with D
// the sum of single-artery admittances attached to each hydraulic node.
void scattering(double compliance, int nt, int nf, bool swap) {
    auto upstream=pairFace(false), downstream=pairFace(true);
    upstream.material.compliance=downstream.material.compliance=compliance;
    const double b=2.*area/beta, plus=std::sqrt(area*b/rho), minus=std::sqrt(area*(b+2.*compliance)/rho);
    const double d=(plus+minus)*.5, h=(plus-minus)*.5, eps=.01;
    const int i=swap ? 1 : 0, j=1-i;
    upstream.interior.p[i]+=eps;
    upstream.interior.q[i]=d*eps;
    upstream.interior.q[j]=h*eps;
    std::vector<Face> faces{upstream,downstream};
    for (int r=0;r<nt;++r) faces.push_back(single(upstream.ports[i].node,.25,r%3!=1));
    for (int r=0;r<nf;++r) faces.push_back(single(upstream.ports[j].node,.25,r%2==0));
    const auto solved=solveJunctions(faces,rho);
    const double x=2.*d+.25*nt*plus, z=2.*d+.25*nf*plus, y=2.*h, det=x*z-y*y;
    const double t=(2.*d*z-2.*h*y)/det, f=(2.*h*x-2.*d*y)/det;
    near((solved.internal[i].head-base)/eps,t,6.e-7,"incident node transmission");
    near((solved.internal[j].head-base)/eps,f,6.e-7,"opposite lumen reflection");
    check(solved.internal[i].degree==std::size_t(nt+2) && solved.internal[j].degree==std::size_t(nf+2),
          "junction degree");
    for (const auto& node : solved.internal) near(node.imbalance,0.,2.1e-17,"scattering flow deficit");
    if (compliance==0.) near(solved.traces[1].q[j],0.,1.e-21,"locked lumen leaked");
    else check(std::abs(f)>1.e-3,"unobservable cross reflection");
    if (!swap) std::cout << "branches=" << nt << '/' << nf << " transmission=" << t
                         << " opposite=" << f << " measured=" << (solved.internal[j].head-base)/eps << '\n';
}

void junctions() {
    // Two different FL junctions couple to the same TL junction. A diagonal
    // solve at each hydraulic node cannot satisfy these end blocks together.
    std::vector<Face> faces{pairFace(false,10,20),pairFace(true,10,30),
                            single(10,.4),single(20,.6),single(30,.4,false)};
    faces[0].interior={{8700.,7870.},{4.e-5,-7.e-6}};
    faces[1].interior={{8350.,7920.},{1.e-5,4.e-6}};
    faces[1].material={{1.5e-4,2.7e-4},{58000.,90000.},{8300.,7800.},1.e-8};
    faces[2].ports[0].resistance=3.2e7;
    faces[3].ports[0].loss=2.3;
    faces[4].ports[0].loss=.8;
    faces[4].interior.p[0]=8250.;
    const auto result=solveJunctions(faces,rho);
    check(result.internal.size()==3,"wrong node count");
    std::map<int,double> flux,power,head;
    for (const auto& n : result.internal) head[n.node]=n.head;
    for (std::size_t k=0;k<faces.size();++k) {
        const auto& f=faces[k];
        const auto v=result.traces[k];
        const auto fromCompatibility=characteristic(f,v.p,rho);
        const auto a=state(f.material,v).a, ref=state(f.material,f.interior).a;
        for (int i=0;i<f.size();++i) {
            const auto& end=f.ports[i];
            const double w=f.sign()*v.q[i], h=v.p[i]+.5*rho*std::pow(w/a[i],2);
            const double drop=end.resistance*w+.5*rho*end.loss*w*std::abs(w)/(ref[i]*ref[i]);
            flux[end.node]+=w;
            power[end.node]+=w*h;
            near(h+drop,head.at(end.node),2.e-9,"total pressure and end losses");
            near(fromCompatibility.q[i],v.q[i],1.e-19,"changed compatible branch flux");
        }
    }
    for (const auto& n : result.internal) {
        near(flux[n.node],0.,2.1e-17,"individual node conservation");
        check(n.dissipation>0. && power[n.node]<0.,"nonpassive junction");
        near(power[n.node],-n.dissipation,3.e-13,"power audit");
    }
    std::reverse(faces.begin(),faces.end());
    for (auto& f : faces) {
        f.left=!f.left;
        for (double& q : f.interior.q) q=-q;
    }
    const auto reversed=solveJunctions(faces,rho);
    for (std::size_t k=0;k<faces.size();++k) {
        const auto other=reversed.traces[faces.size()-1-k];
        for (int i=0;i<faces[faces.size()-1-k].size();++i) {
            near(other.p[i],result.traces[k].p[i],1.e-8,"orientation changed pressure");
            near(other.q[i],-result.traces[k].q[i],1.e-17,"orientation changed flux");
        }
    }

    // The blind lumen still has a pressure response to the open side.
    for (bool left : {true,false}) for (int blind : {0,1}) {
        auto f=pairFace(left);
        auto t=single(f.ports[1-blind].node,.9,!left);
        t.interior.p[0]=8500.;
        f.ports[blind].terminal=Boundary{};
        std::array ends{f,t};
        const auto s=solveJunctions(ends,rho);
        near(s.traces[0].q[blind],0.,0.,"blind end leaked");
        check(s.traces[0].p[blind]>base+5.,"blind end decoupled");
        near(s.traces[0].q[1-blind],s.traces[1].q[0],2.1e-17,"blind/branch flow");
        ends[0].ports[blind].terminal=Boundary{Kind::resistance,7900.,1.6e8};
        const auto v=solveJunctions(ends,rho).traces[0];
        near(v.p[blind]+f.sign()*v.q[blind]*1.6e8,7900.,2.e-9,"resistance sign");
        ends[0].ports[blind].terminal=Boundary{Kind::pressure,8050.};
        near(solveJunctions(ends,rho).traces[0].p[blind],8050.,2.e-9,"mixed static pressure");
    }
}

void highResistance() {
    // A nearly closed terminal still passes a small, reversible flow. The
    // returned trace must satisfy both the load and the incoming wave curve.
    for (bool left : {true,false}) for (double downstream : {5000.,11000.}) {
        for (auto f : {single(10,1.,left),pairFace(left)}) {
            const double resistance=1.e12;
            f.ports[0].terminal=Boundary{Kind::resistance,downstream,resistance};
            if (f.paired) f.ports[1].terminal=Boundary{};
            const auto v=solveJunctions(std::array{f},rho).traces[0];
            const auto compatible=characteristic(f,v.p,rho);
            const double w=f.sign()*v.q[0];
            check(w*(downstream-base)>0.,"high resistance reversed or blocked the flow");
            near(v.p[0]+resistance*w,downstream,2.e-9,"high-resistance pressure balance");
            for (int i=0;i<f.size();++i)
                near(v.q[i],compatible.q[i],2.e-17,"high-resistance characteristic mismatch");
            if (f.paired) near(v.q[1],0.,0.,"high resistance leaked into a blind end");
        }
    }
    // A flux smaller than the absolute tolerance can still be supercritical.
    auto tiny=single(10,1.e-15);
    tiny.ports[0].terminal=Boundary{Kind::resistance,base+.001,1.e14};
    rejects([&] { solveJunctions(std::array{tiny},rho); },"accepted a supercritical load flux");
}

void endOpening() {
    // A zero-storage opening can also close the two exposed ends of one
    // pair. There are only two vessel ports, one at each hydraulic node.
    for (bool left : {true,false}) for (double sign : {-1.,1.}) {
        auto f=pairFace(left);
        f.interior.p[0]+=sign*340.;
        const std::array holes{NodeTear{"first",10,20,1.e7,1.e12},
                               NodeTear{"second",10,20,6.e7}};
        const auto sol=solveJunctions(std::array{f},rho,holes);
        check(sol.internal.size()==2 && sol.openings.size()==2,"end opening count");
        double q=0., power=0.;
        for (std::size_t k=0;k<holes.size();++k) {
            const auto h=sol.openings[k];
            check(h.flow*sign>0.,"opening reversed the pressure gradient");
            near(h.deltaHead,sol.internal[0].head-sol.internal[1].head,1.e-11,"opening pressure");
            near(h.deltaHead,(holes[k].resistance+holes[k].quadratic*std::abs(h.flow))*h.flow,
                 1.e-10,"opening law");
            q+=h.flow;
            power+=h.flow*h.deltaHead;
        }
        for (int i=0;i<2;++i) {
            near(sol.internal[i].imbalance,0.,2.1e-17,"opening mass");
            near(f.sign()*sol.traces[0].q[i],i==0 ? -q : q,2.1e-17,"opening orientation");
            power+=sol.internal[i].power+sol.internal[i].dissipation;
        }
        near(power,0.,4.e-13,"opening absorbed wrong power");
        f.ports[0].terminal=Boundary{};
        rejects([&] { solveJunctions(std::array{f},rho,holes); },"overconstrained end tear");
    }
}

void nodeBoundary() {
    // Construct the external supplies from arbitrary compatible end pressures.
    // There is no inflow tube, and neither supply equals its local vessel flow.
    for (bool left : {true,false}) for (double sign : {-1.,1.}) {
        auto f=pairFace(left);
        f.ports[1].resistance=1.7e6;
        f.ports[0].loss=.31;
        const auto v=characteristic(f,{base+sign*87.,base-sign*37.},rho);
        const auto a=state(f.material,v).a;
        Pair head{}, injection{};
        for (int i=0;i<2;++i) {
            const double w=injection[i]=f.sign()*v.q[i], u=w/a[i];
            head[i]=v.p[i]+.5*rho*u*u+f.ports[i].resistance*w+
                .5*rho*f.ports[i].loss*w*std::abs(w)/(area*area);
        }
        const std::array holes{NodeTear{"one",10,20,6.5e7},NodeTear{"two",10,20,3.2e7}};
        const double q=(head[0]-head[1])*(1./holes[0].resistance+1./holes[1].resistance);
        injection[0]+=q;
        injection[1]-=q;
        for (double r : {0.,1.e-9,3.9e7,1.e8,2.e8,9.e9}) {
            const std::array supplies{
                NodeBoundary{20,{r ? Kind::resistance : Kind::pressure,head[1]+r*injection[1],r}},
                NodeBoundary{10,{Kind::flow,injection[0]}}};
            const auto s=solveJunctions(std::array{f},rho,holes,supplies);
            check(s.internal.size()==2,"source count");
            for (int i=0;i<2;++i) {
                const auto& n=s.internal[i];
                near(s.traces[0].p[i],v.p[i],6.e-9,"manufactured end pressure");
                near(s.traces[0].q[i],v.q[i],3.e-16,"manufactured end flow");
                near(n.head,head[i],6.e-9,"boundary should use total head");
                near(n.injection,injection[i],4.e-16,"node source sign");
                near(n.power+n.dissipation+n.head*(n.transfer-n.injection),0.,4.e-13,"supply power");
                near(n.imbalance,0.,2.1e-17,"external node mass");
                check(n.headError<=2.e-9,"node boundary residual");
            }
        }
    }
    const auto f=single(1);
    const auto solve=[&](NodeBoundary b){ solveJunctions(std::array{f},rho,{},std::array{b}); };
    rejects([&]{ solve({1,{Kind::resistance,base,0.}}); },"zero R on supply");
    rejects([&]{ solve({1,{Kind::flow,0.,1.}}); },"source with resistance");
    rejects([&]{ solve({2,{}}); },"supply on absent node");
    rejects([&]{ solve({1,{Kind::flow,std::numeric_limits<double>::infinity()}}); },"infinite supply");
    const NodeBoundary b{1,{Kind::flow,2.e-6}};
    rejects([&]{ solveJunctions(std::array{f},rho,{},std::array{b,b}); },"duplicate source");
}

void inertialOpenings() {
    // The pressure difference is imposed independently of volume flux.
    // A static link in parallel exercises mixed algebraic/dynamic rows.
    constexpr double h=-42., R=3.e7, L=1.2e5, q0=2.4e-6;
    const std::array drive{NodeBoundary{10,{Kind::pressure,base+h}},
                           NodeBoundary{20,{Kind::pressure,base}}};
    std::array links{NodeTear{"static",10,20,2.e7},NodeTear{"dynamic",10,20,R,0.,L}};
    for (bool left : {true,false}) {
        const std::array faces{pairFace(left)};
        rejects([&]{ solveJunctions(faces,rho,links,drive); },"missing initial discharge");
        std::array start{NodeTransfer{},NodeTransfer{0.,q0}};
        const auto initial=solveJunctions(faces,rho,links,drive,{start,0.});
        near(initial.openings[1].flow,q0,0.,"snapshot changed opening");
        near(initial.openings[1].deltaHead,h,2.e-9,"dynamic snapshot pressure");
        near(initial.openings[0].flow,h/2.e7,1.e-16,"algebraic opening with inertance");
        // A vanishingly small step must not require subtracting two large
        // inertial pressure terms or dividing by the resolved flow change.
        const auto tiny=solveJunctions(faces,rho,links,drive,{initial.openings,1.e-25});
        near(tiny.openings[1].flow,q0,0.,"unresolved impulse");
        rejects([&]{ solveJunctions(faces,rho,links,drive,{start,-1.}); },"negative opening dt");
        rejects([&]{ solveJunctions(faces,rho,links,drive,{std::span(start).first(1),0.}); },
                "partial opening vector");
        constexpr double T=2.*L/R;
        double previous=1.;
        for (int n : {8,16,32,64,128}) {
            const double dt=T/n;
            auto u=initial.openings;
            double dissipated=0., work=0.;
            for (int i=0;i<n;++i) {
                const auto next=solveJunctions(faces,rho,links,drive,{u,dt});
                const double a=u[1].flow, b=next.openings[1].flow;
                near(L*(b-a)/dt+.5*R*(a+b),h,3.e-9,"discrete inertial pressure");
                dissipated+=.25*dt*R*(a+b)*(a+b);
                work+=.5*dt*h*(a+b);
                u=next.openings;
            }
            const double q=u[1].flow;
            near(.5*L*(q*q-q0*q0)+dissipated,work,3.e-17,"opening energy");
            const double exact=h/R+(q0-h/R)*std::exp(-R*T/L);
            const double err=std::abs(q-exact)/std::abs(q0-h/R);
            check(q<0. && err<.27*previous,"wrong inertial relaxation order or no reversal");
            previous=err;
        }
        check(previous<6.e-6,"inertial relaxation limit");
    }
    links[1].inertance=-1.;
    rejects([&]{ solveJunctions(std::array{pairFace(true)},rho,links,drive); },"negative inertance");
}

void smallHeadDrop() {
    // Thin, broad openings have a small linear resistance. Near zero flow
    // a single ulp of either absolute head is already > R*flowTolerance.
    for (double sign : {-1.,1.}) for (bool left : {false,true}) {
        auto f=pairFace(left);
        f.interior.p={13200.,13200.};
        f.material.reference=f.interior.p;
        f.material.compliance=0.;
        const std::array holes{NodeTear{"broad",10,20,4.1e3,1.06e10}};
        const std::array feed{NodeBoundary{10,{Kind::flow,sign*1.73e-8}}};
        const auto sol=solveJunctions(std::array{f},rho,holes,feed);
        const auto [dp,q]=sol.openings.front();
        check(q*sign>0. && q*dp>0.,"small transfer lost direction");
        near(dp,(4.1e3+1.06e10*std::abs(q))*q,2.e-9,"small pressure drop");
        near(f.sign()*sol.traces[0].q[1],q,2.1e-17,"small FL balance");
        near(f.sign()*sol.traces[0].q[0]+q,sign*1.73e-8,2.1e-17,"small TL balance");
    }
}

void invalid() {
    auto f=pairFace(true);
    auto solve=[&] { solveJunctions(std::span(&f,1),rho); };
    rejects(solve,"accepted open end");
    f.ports[1].node=10;
    rejects(solve,"accepted implicit shunt");
    f=pairFace(true);
    f.ports[0].terminal=Boundary{};
    f.ports[1].terminal=Boundary{};
    f.ports[0].resistance=1.e7;
    rejects(solve,"accepted terminal and internal loss on same end");
    f.ports[0].resistance=0.;
    f.interior.q[0]=.003;
    rejects(solve,"non-subcritical inlet");
    f.interior.q={};
    rejects([&] { characteristic(f,{-1.e5,base},rho); },"collapsed trace");
    f.ports[0].terminal=Boundary{Kind::flow,.1};
    rejects(solve,"supercritical target");
    f=pairFace(true);
    auto g=pairFace(false);
    g.ports[1].terminal=Boundary{};
    rejects([&] { solveJunctions(std::array{f,g},rho); },"node overconstraint");
    g.ports[1].terminal.reset();
    g.ports[0].loss=-1.;
    rejects([&] { solveJunctions(std::array{f,g},rho); },"active loss");
}

void clockAndRollback(bool unsteady) {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.0035}
solver: {scheme: dissection, Period: 0.002, Ccfl: 0.4, dt: 0.001}
dissection:
  pairs:
    - {trueLumen: T, falseLumen: F, flapCompliance: 4.0e-9}
network:
  - {label: T, sn: 1, tn: 2, M: 4, L: 0.04, beta: 60000, A0: 2.0e-4, Pd: 8000,
     inlet: {type: flow, value: [[0,0], [0.00011,1.0e-6], [0.002,0]]}}
  - {label: F, sn: 3, tn: 4, M: 4, L: 0.04, beta: 60000, A0: 2.0e-4, Pd: 8000,
     inlet: wall, outlet: wall}
  - {label: A, sn: 2, tn: 5, M: 3, L: 0.03, beta: 50000, A0: 2.0e-4, Pd: 8000,
     outlet: {type: wk3, R1: 1.5e7, R2: 2.0e8, Cc: 1.5e-9, Pout: 7800}}
)");
    if (unsteady) cfg["solver"]["wall_friction"]="zielke";
    Network net(cfg);
    check(net.samples().size()==11,"unexpected number of physical cells");
    const auto v=net.bloodVolume();
    rejects([&] { net.advance(-.1); },"negative dt");
    near(net.time(),0.,0.,"invalid dt committed");
    auto first=net.advance(.1);
    near(first.dt,.00011,0.,"skipped inlet knot");
    const auto snapshot=net.junctions();
    near(snapshot.time,net.time(),0.,"snapshot time");
    check(snapshot.ports.size()==6 && snapshot.internal.size()==1,"snapshot port count");
    double flow=0.;
    for (const auto& end : snapshot.ports) {
        if (end.node==1) {
            near(end.flow,1.e-6,0.,"wrong trace at knot");
            check(end.label=="T" && end.lumen==Lumen::trueLumen && end.partner=="F",
                  "wrong branch metadata");
        }
        if (end.node==2) flow+=end.fromNode();
    }
    near(flow,0.,2.1e-17,"snapshot mass");
    near(net.bloodVolume(),v+first.externalVolume,5.e-19,"blood ledger");
    bool nextPeriod=false;
    for (int i=0;i<100 && net.time()<.00211;++i) {
        const auto before=net.time();
        const auto s=net.advance(.00029);
        near(net.time()-before,s.dt,0.,"network step and accepted clock differ");
        check(s.dt>0. && s.dt<=.00029,"bad user step bound");
        near(s.volumeDefect,0.,5.e-19,"network step balance");
        if (net.time()==.002) nextPeriod=true;
    }
    check(nextPeriod,"missed period boundary");
    near(net.time(),.00211,2.e-18,"missed repeated waveform knot");

    // The first stage is admissible. No positive trial in the retry budget
    // can serve this second-stage load. Neither lumens nor clock may commit.
    cfg["network"][0]["inlet"]["value"][1][1]=1.e12;
    if (unsteady) {
        cfg["network"][2]["Qinit"]=1.e-6;
        cfg["network"][1].remove("outlet");
        cfg["dissection"]["nodeTears"]=YAML::Load(
            "[{id: dyn, trueNode: 2, falseNode: 4, R: 1.1e7, inertance: 1.e5, Qinit: -1.e-6}]");
    }
    Network failed(cfg);
    const auto start=failed.samples();
    const auto originalEnds=failed.junctions().ports;
    rejects([&] { failed.advance(.001); },"invalid predictor was accepted");
    const auto end=failed.samples();
    if (unsteady) near(failed.junctions().openings.at(0).flow,-1.e-6,0.,"failed step changed tear");
    const auto currentEnds=failed.junctions().ports;
    for (std::size_t k=0;k<originalEnds.size();++k) {
        near(currentEnds[k].pressure,originalEnds[k].pressure,0.,"failed step changed load pressure");
        near(currentEnds[k].flow,originalEnds[k].flow,0.,"failed step changed port flow");
    }
    near(failed.time(),0.,0.,"failed step changed time");
    near(failed.bloodVolume(),v,0.,"failed step changed blood volume");
    for (std::size_t k=0;k<end.size();++k) {
        near(start[k].area,end[k].area,0.,"failed step changed area");
        near(start[k].flow,end[k].flow,0.,"failed step changed flow");
        check(start[k].wallShear.has_value()==unsteady &&
              start[k].wallShear==end[k].wallShear,"failed step changed wall history");
    }
}
} // namespace
int main() try {
    eigenSpace();
    for (bool swap : {false,true}) {
        scattering(flap,1,0,swap);
        scattering(flap,10,4,swap);
        scattering(0.,2,0,swap);
    }
    junctions();
    highResistance();
    endOpening();
    nodeBoundary();
    inertialOpenings();
    smallHeadDrop();
    invalid();
    clockAndRollback(false);
    clockAndRollback(true);
    std::cout << "dissection network checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
