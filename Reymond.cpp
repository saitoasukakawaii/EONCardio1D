#include "eoncardio1d/ReymondFlow.hpp"
#include "eoncardio1d/ReymondHeart.hpp"
#include "PressureAssembly.hpp"
#include "ReymondNodal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace eon::cardio1d::reymond {
namespace {
using std::size_t;
using Assembly=eon::cardio1d::detail::PressureAssembly;
bool positive(double x) { return x>0. && std::isfinite(x); }
bool nonnegative(double x) { return x>=0. && std::isfinite(x); }
void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}
void maximum(double& v, double x) {
    if (!std::isfinite(x)) throw std::runtime_error("nonfinite Reymond residual");
    v=std::max(v,std::abs(x));
}

// Static pressure p at a junction port is an independent iterate when
// total head is continuous. For H = p + rho*(q/A)^2/2, eliminate dp via
// dp = offset + h*dH + flow*dq. Inside each vessel H remains p.
struct Port {
    double offset=0., h=1., flow=0.;
};

struct Flow { double l, r; };

struct Element {
    size_t station;
    double half;
    Flow old, now, trial;
    // Local linearization Q(L,R) = base + Y * deltaP.
    double l0=0., r0=0., ll=0., lr=0., rl=0., rr=0.;

    void condense(const Tangent& row, double volumeRate, double cl, double cr,
                  Port left, Port right) {
        // Volume: sl*dql - sr*dqr = rv + cl*hl*dHl + cr*hr*dHr.
        // Momentum: zl*dql + zr*dqr = -rm - pl*hl*dHl - pr*hr*dHr.
        const double sl=1.-cl*left.flow, sr=1.+cr*right.flow;
        const double zl=row.qL+row.pL*left.flow, zr=row.qR+row.pR*right.flow;
        const double rv=volumeRate-(trial.l-trial.r)+cl*left.offset+cr*right.offset;
        const double rm=row.residual+row.pL*left.offset+row.pR*right.offset;
        const double inv=1./(sr*zl+sl*zr);
        if (!positive(inv)) throw std::domain_error("invalid Reymond momentum tangent at station "+
            std::to_string(station)+" (Q_L="+std::to_string(1.e6*trial.l)+", Q_R="+
            std::to_string(1.e6*trial.r)+" mL/s)");
        l0=trial.l+(zr*rv-sr*rm)*inv;
        r0=trial.r-(zl*rv+sl*rm)*inv;
        ll=(zr*cl-sr*row.pL)*inv*left.h;
        lr=(zr*cr-sr*row.pR)*inv*right.h;
        rl=-(zl*cl+sl*row.pL)*inv*left.h;
        rr=-(zl*cr+sl*row.pR)*inv*right.h;
    }
};

struct Point {
    size_t node;
    double radius;
    Wall wall;
    FlowHistory velocity;
    double epsilon, oldArea;
    WallState trial;
    bool head;
    double pressure;
    Port port{};

    void transform(double nodePressure, double q, double rho, Audit& a) {
        if (!head) return;
        const double u=q/trial.area;
        const double delta=(nodePressure-pressure)-.5*rho*u*u;
        maximum(a.head,delta);
        const double jac=1.-rho*u*u*trial.derivative/trial.area;
        if (!positive(jac)) throw std::domain_error("Reymond total head requires subcritical ports");
        port={delta/jac,1./jac,-rho*u/(trial.area*jac)};
    }
    void update(double dp, double dq) {
        if (head) pressure+=port.offset+port.h*dp+port.flow*dq;
    }
};

struct Outlet {
    size_t node;
    Load base;
    double alpha, beta;
    bool follow;
    double previous;
    Capacitor trial;
    double capacitance=0., g=0., gd=0., inv=0.;

    void prepare(double activation, double k) {
        const double z=1.+beta*activation;
        capacitance=base.C*(1.-alpha*activation);
        g=1./(base.Z*z);
        gd=1./(base.R*(follow ? z : 1.));
        inv=1./(g+gd+k*capacitance);
        if (!positive(inv) || !positive(capacitance) || !positive(g) || !positive(gd))
            throw std::domain_error("invalid Reymond WK3 coefficients");
    }
};
} // namespace

struct Network::Impl {
    Settings s;
    CreepRule creep;
    double k;
    size_t inlet;
    std::optional<Heart> heart;
    Chamber chamber{}, trialChamber{};
    double previousVolume=0.;
    Assembly system;
    std::vector<Assembly::Link> links;
    std::vector<Element> elements;
    std::vector<nodal::Block> blocks;
    std::vector<Point> points;
    std::vector<Outlet> outlets;
    std::vector<double> pressure, balance;
    std::vector<Station> stations;
    std::vector<std::string> vesselLabels;
    std::vector<Sample> samples;
    std::vector<Capacitor> caps;

    Impl(Settings config, const std::vector<Vessel>& vessels, int input, std::optional<Heart> h)
        : s(config), creep(s.dt), k(1.5/s.dt), heart(h) {
        const auto valid=[](Profile p) { return p==Profile::parabolic || p==Profile::womersley; };
        require(positive(k) && positive(s.rho) && positive(s.viscosity) &&
                std::isfinite(s.initialPressure) && std::isfinite(s.initialFlow) &&
                std::isfinite(s.venousPressure) && valid(s.shear) && valid(s.convection) &&
                (s.junction==Junction::pressure || s.junction==Junction::totalHead) &&
                (s.history==HistoryOrder::linear || s.history==HistoryOrder::quadratic) &&
                (s.spatial==Spatial::element || s.spatial==Spatial::nodal),
                "invalid Reymond settings");
        require(!s.conicalFriction || (s.spatial==Spatial::element && s.instantaneousParabolic &&
                s.shear==Profile::parabolic),"Reymond conical friction requires element, instantaneous area and parabolic shear");
        if (h) {
            require(positive(s.initialPressure) && std::isfinite(h->deadVolume) &&
                    positive(h->initialVolume-h->deadVolume) && positive(h->initialVolume) &&
                    positive(h->fillingPressure) && positive(h->fillingResistance) &&
                    nonnegative(h->kappa) && positive(h->maximumElastance),"invalid Reymond heart");
            chamber={h->initialVolume,h->fillingPressure,0.,0.};
            previousVolume=h->initialVolume;
        }
        std::map<int,size_t> index;
        std::map<int,size_t> degree;
        std::set<std::string> labels;
        std::set<int> loaded;
        size_t total=0;
        for (const auto& v : vessels) {
            require(v.start>=0 && v.end>=0 && v.start!=v.end && !v.label.empty() &&
                    labels.insert(v.label).second,"invalid Reymond vessel label or nodes");
            require(positive(v.length) && positive(v.proximalRadius) && positive(v.distalRadius) &&
                    nonnegative(v.creep) && v.elements>0 && v.elements<=100000-total,
                    "invalid Reymond vessel size, creep or mesh");
            total+=v.elements;
            for (int id : {v.start,v.end}) {
                index.emplace(id,index.size());
                ++degree[id];
            }
            if (v.load) loaded.insert(v.end);
            if (v.compression) {
                const auto [e,a,b,f]=*v.compression;
                require(heart && nonnegative(e) && e<1. && nonnegative(a) && a<1. &&
                        nonnegative(b) && (v.load || (a==0. && b==0. && !f)),
                        "invalid Reymond coronary compression");
            }
        }
        require(index.contains(input) && !loaded.empty() && !loaded.contains(input),
                "missing or misplaced Reymond inlet or outlet");
        for (const auto& [id,n] : degree)
            require(id==input || ((n==1)==loaded.contains(id)),
                    "Reymond requires WK3 at every non-inlet leaf and only there");
        inlet=index.at(input);
        size_t n=index.size();
        std::vector<std::vector<size_t>> adjacent(n);
        points.reserve(total+vessels.size());
        if (s.spatial==Spatial::element) elements.reserve(total);
        else blocks.reserve(vessels.size());
        links.reserve(s.spatial==Spatial::element ? total : vessels.size());
        const double p=s.initialPressure, q=s.initialFlow;
        for (size_t i=0; i<vessels.size(); ++i) {
            const auto& v=vessels[i];
            const auto a=index.at(v.start), b=index.at(v.end);
            vesselLabels.push_back(v.label);
            adjacent[a].push_back(b);
            adjacent[b].push_back(a);
            const auto response=v.compression.value_or(Compression{0.,0.,0.,false});
            const double dx=v.length/v.elements;
            require(positive(dx*.5),"unrepresentable Reymond mesh spacing");
            if (s.spatial==Spatial::nodal) {
                blocks.emplace_back(points.size(),v.elements,dx,q);
                links.push_back({a,b,{}});
            }
            for (size_t j=0; j<=v.elements; ++j) {
                const size_t id=j==0 ? a : j==v.elements ? b : n++;
                const double t=double(j)/v.elements;
                const double r=std::lerp(v.proximalRadius,v.distalRadius,t);
                if (j && s.spatial==Spatial::element) {
                    elements.push_back({points.size()-1,.5*dx,{q,q},{q,q},{q,q}});
                    links.push_back({points.back().node,id,{}});
                }
                Wall wall(r,v.distensibility,s.creep ? v.creep : 0.,v.externalPressure);
                const auto z=wall.initialize(p);
                FlowHistory history(s,r,q);
                const auto flow=history.evaluate(q,z);
                const bool joint=s.junction==Junction::totalHead && id!=inlet &&
                                 (!j || (j==v.elements && !v.load));
                points.push_back({id,r,wall,history,response.epsilon,z.area,z,joint,p});
                stations.push_back({i,t*v.length});
                samples.push_back({p,q,z.area,z.elasticArea,flow.wallStress,flow.momentum});
            }
            if (v.load) {
                const auto [z,res,c]=*v.load;
                require(positive(z) && positive(res) && positive(c),"invalid Reymond WK3 load");
                const double initial=c*(p-s.venousPressure);
                require(std::isfinite(initial),"invalid Reymond initial WK3 volume");
                caps.push_back({i,p,initial,(p-s.venousPressure)/res});
                outlets.push_back({b,*v.load,response.alpha,response.beta,response.followZ,
                                   initial,caps.back()});
                outlets.back().prepare(0.,k);
            }
        }
        std::vector<bool> seen(index.size());
        std::vector<size_t> todo{inlet};
        seen[inlet]=true;
        for (size_t i=0; i<todo.size(); ++i)
            for (size_t j : adjacent[todo[i]]) if (!seen[j]) {
                todo.push_back(j);
                seen[j]=true;
            }
        require(todo.size()==index.size(),"disconnected Reymond network");
        pressure.assign(n,p);
        balance.resize(n);
        system.prepare(s.spatial==Spatial::nodal ? index.size() : n,links);
    }

    double rate(double next, double now, double old) const {
        return k*((next-now)-(now-old)/3.);
    }

    End end(size_t j, double next, double now, double old) const {
        const auto& p=points[j];
        return {p.trial,p.velocity.evaluate(next,p.trial),p.radius,rate(next,now,old)};
    }

    void prepare() {
        for (size_t i=0; i<points.size(); ++i) {
            auto& p=points[i];
            p.pressure=pressure[p.node]=samples[i].p;
            if (p.head) {
                const double u=samples[i].q/samples[i].area;
                pressure[p.node]+=.5*s.rho*u*u;
            }
            p.wall.prepare(creep);
            p.velocity.prepare(samples[i].q);
        }
        for (auto& e : elements) e.trial=e.now;
        for (auto& b : blocks) for (size_t i=0; i<=b.m; ++i) b.flow[i]=samples[b.start+i].q;
    }

    // Capacitor volume, not just pressure, carries history. This accounts
    // for the C'(t)*(Pc-Pv) term when the coronary bed is compressed.
    double terminate(double drive, Audit& a) {
        double activation=0.;
        if (heart) {
            const double history=chamber.volume+(chamber.volume-previousVolume)/3.;
            const auto beat=ejection(*heart,drive,k,history,pressure[inlet]);
            trialChamber=beat.state;
            // Eq. 20 uses the loaded elastance in Eq. 21. Re-evaluate it
            // at each trial pressure. The sparse inner tangent freezes this
            // scalar, but the stopping test uses the fully coupled residual.
            activation=drive*(1.-heart->kappa*beat.state.ejection)/heart->maximumElastance;
            if (!(activation>=0. && activation<=1.))
                throw std::domain_error("invalid Reymond loaded elastance");
            system.diagonal(inlet,beat.conductance);
            a.inletFlow=beat.state.ejection;
            const double dv=rate(trialChamber.volume,chamber.volume,previousVolume);
            maximum(a.heart,dv+a.inletFlow-trialChamber.filling);
            a.inventoryRate=dv-trialChamber.filling;
            a.totalVolume=trialChamber.volume;
        } else {
            a.inletFlow=drive;
            a.inventoryRate=-drive;
        }
        balance[inlet]=-a.inletFlow;
        system.rhs[inlet]=a.inletFlow;
        for (size_t i=0; i<outlets.size(); ++i) {
            auto& t=outlets[i];
            t.prepare(activation,k);
            const double v=caps[i].storage, history=v+(v-t.previous)/3.;
            const double u=pressure[t.node]-s.venousPressure;
            const double pc=(t.g*u+k*history)*t.inv;
            const double flow=t.g*(u-pc), discharge=t.gd*pc;
            const double storage=t.capacitance*pc;
            t.trial={caps[i].vessel,pc+s.venousPressure,storage,discharge};
            const double dv=rate(storage,v,t.previous);
            maximum(a.load,flow-discharge-dv);
            a.inventoryRate+=dv+discharge;
            a.totalVolume+=storage;
            a.distalFlow+=discharge;
            balance[t.node]+=flow;
            system.diagonal(t.node,t.g*(t.gd+k*t.capacitance)*t.inv);
            system.rhs[t.node]-=flow;
        }
        return activation;
    }

    // One-sided continuity at a vessel end. Inside, retain both PDEs.
    // The space derivative acts on the entire momentum flux (Eq. 2).
    void addBlock(size_t id, Audit& a) {
        auto& b=blocks[id];
        const auto& [l,r,slots]=links[id];
        auto& band=b.band;
        band.clear();
        for (size_t i=0; i<=b.m; ++i) {
            auto& p=points[b.start+i];
            if (!i || i==b.m) p.transform(pressure[p.node],b.flow[i],s.rho,a);
            b.flux[i]=p.velocity.evaluate(b.flow[i],p.trial);
        }
        const auto addPressure=[&](size_t row, size_t i, double factor) {
            if (i>0 && i<b.m) band.add(row,b.p(i),factor);
            else {
                const auto port=points[b.start+i].port;
                auto& rhs=band.rhs(row);
                rhs.offset-=factor*port.offset;
                (i==0 ? rhs.left : rhs.right)-=factor*port.h;
                band.add(row,b.q(i),factor*port.flow);
            }
        };
        for (size_t i=0; i<=b.m; ++i) {
            const auto j=b.start+i;
            const auto& p=points[j];
            const auto& wall=p.trial;
            const auto row=i==0 ? 0 : b.p(i);
            const double weight=nodal::weight(i,b.m);
            const double dv=b.dx*rate(wall.area,samples[j].area,p.oldArea);
            const double mass=dv+b.divergence(i,row);
            maximum(a.mass,mass);
            a.inventoryRate+=weight*dv;
            a.totalVolume+=weight*b.dx*wall.area;
            band.rhs(row).offset=-mass;
            addPressure(row,i,b.dx*k*wall.derivative);
            if (i==0 || i==b.m) continue;

            const auto m=b.q(i);
            const double il=s.rho/wall.area;
            const double perimeter=2.*std::numbers::pi*p.radius/s.rho;
            const double shear=perimeter*b.flux[i].radiusRatio;
            const double rateQ=rate(b.flow[i],samples[j].q,b.previous[i]);
            const double force=il*(b.dx*(rateQ-shear*b.flux[i].wallStress)
                            +.5*(b.flux[i+1].momentum-b.flux[i-1].momentum));
            const double res=.5*(points[j+1].pressure-points[j-1].pressure)+force;
            maximum(a.momentum,res);
            band.rhs(m).offset=-res;
            addPressure(m,i-1,-.5*(1.+il*b.flux[i-1].momentumP));
            addPressure(m,i,-force*wall.derivative/wall.area-il*b.dx*perimeter*b.flux[i].tractionP);
            addPressure(m,i+1,.5*(1.+il*b.flux[i+1].momentumP));
            band.add(m,b.q(i-1),-.5*il*b.flux[i-1].momentumQ);
            band.add(m,b.q(i),il*b.dx*(k-shear*b.flux[i].stressQ));
            band.add(m,b.q(i+1),.5*il*b.flux[i+1].momentumQ);
        }
        band.solve();
        const auto& left=b.inlet();
        const auto& right=b.outlet();
        balance[l]+=b.flow.front();
        balance[r]-=b.flow.back();
        system.add(slots,left.left,left.right,-right.left,-right.right);
        system.rhs[l]-=b.flow.front()+left.offset;
        system.rhs[r]+=b.flow.back()+right.offset;
    }

    bool assemble(double drive, Audit& a) {
        system.clear();
        std::fill(balance.begin(),balance.end(),0.);
        const double activation=terminate(drive,a);
        for (size_t i=0; i<points.size(); ++i) {
            auto& p=points[i];
            if (!p.head) p.pressure=pressure[p.node];
            try {
                p.trial=p.wall.evaluate(p.pressure,1.-p.epsilon*activation);
            } catch (const std::domain_error& err) {
                const auto& x=stations[i];
                throw std::domain_error(std::string(err.what())+" at station "+std::to_string(i)+
                    " ("+vesselLabels[x.vessel]+", x="+std::to_string(x.distance)+
                    " m, trial P="+std::to_string(p.pressure/mmHg)+
                    " mmHg, previous A/A0="+std::to_string(samples[i].area/p.wall.referenceArea())+")");
            }
        }
        for (size_t i=0; i<elements.size(); ++i) {
            auto& e=elements[i];
            const auto& [l,r,slots]=links[i];
            const auto j=e.station;
            const auto left=end(j,e.trial.l,e.now.l,e.old.l);
            const auto right=end(j+1,e.trial.r,e.now.r,e.old.r);
            auto& pl=points[j];
            auto& pr=points[j+1];
            pl.transform(pressure[l],e.trial.l,s.rho,a);
            pr.transform(pressure[r],e.trial.r,s.rho,a);
            auto row=momentum(s.rho,e.half,k,pl.pressure-pr.pressure,left,right,!s.conicalFriction);
            if (s.conicalFriction)
                row=row+conicalFriction(2.*e.half,s.viscosity,left.wall,right.wall,e.trial.l,e.trial.r);
            const double dv=e.half*(rate(left.wall.area,samples[j].area,points[j].oldArea)
                                  +rate(right.wall.area,samples[j+1].area,points[j+1].oldArea));
            maximum(a.mass,dv-(e.trial.l-e.trial.r));
            maximum(a.momentum,row.residual);
            a.inventoryRate+=dv;
            a.totalVolume+=e.half*(left.wall.area+right.wall.area);
            balance[l]+=e.trial.l;
            balance[r]-=e.trial.r;
            e.condense(row,dv,e.half*k*left.wall.derivative,e.half*k*right.wall.derivative,
                       pl.port,pr.port);
            system.add(slots,e.ll,e.lr,-e.rl,-e.rr);
            system.rhs[l]-=e.l0;
            system.rhs[r]+=e.r0;
        }
        for (size_t i=0; i<blocks.size(); ++i) addBlock(i,a);
        for (double q : balance) maximum(a.junction,q);
        if (!std::isfinite(a.inventoryRate) || !std::isfinite(a.totalVolume) ||
            !std::isfinite(a.distalFlow))
            throw std::runtime_error("invalid Reymond inventory");
        return a.mass<=2.e-16 && a.momentum<=2.e-8 && a.head<=2.e-8 && a.junction<=2.e-16 &&
               a.load<=2.e-16 && a.heart<=2.e-16 && std::abs(a.inventoryRate)<=5.e-15;
    }

    void correct() {
        system.solve();
        const auto& d=system.rhs;
        for (size_t j=0; j<d.size(); ++j) pressure[j]+=d[j];
        for (size_t i=0; i<blocks.size(); ++i) {
            const double dl=d[links[i].left], dr=d[links[i].right];
            auto& b=blocks[i];
            for (size_t u=0; u<=b.m; ++u) {
                auto& p=points[b.start+u];
                const double dq=b.band.solution(b.q(u))(dl,dr);
                b.flow[u]+=dq;
                if (!u || u==b.m) p.update(u ? dr : dl,dq);
                else pressure[p.node]+=b.band.solution(b.p(u))(dl,dr);
            }
        }
        for (size_t i=0; i<elements.size(); ++i) {
            const double dl=d[links[i].left], dr=d[links[i].right];
            auto& e=elements[i];
            const Flow updated{e.l0+e.ll*dl+e.lr*dr,e.r0+e.rl*dl+e.rr*dr};
            points[e.station].update(dl,updated.l-e.trial.l);
            points[e.station+1].update(dr,updated.r-e.trial.r);
            e.trial=updated;
        }
    }

    void commit(Audit& a) noexcept {
        const auto accept=[&](size_t j, double q) {
            auto& p=points[j];
            auto& u=samples[j];
            const auto flux=p.velocity.evaluate(q,p.trial);
            a.minAreaRatio=std::min(a.minAreaRatio,p.trial.area/p.wall.referenceArea());
            p.oldArea=u.area;
            p.wall.commit(creep,p.trial.elasticArea);
            p.velocity.commit(u.q,q);
            u={p.pressure,q,p.trial.area,p.trial.elasticArea,flux.wallStress,flux.momentum};
        };
        for (auto& b : blocks) for (size_t u=0; u<=b.m; ++u) {
            b.previous[u]=samples[b.start+u].q;
            accept(b.start+u,b.flow[u]);
        }
        for (auto& e : elements) {
            // Just one update at a shared interior station. Its two flow
            // values have already passed the junction residual test.
            accept(e.station,e.trial.l);
            const auto j=e.station+1;
            if (j+1==stations.size() || stations[j+1].vessel!=stations[j].vessel)
                accept(j,e.trial.r);
            e.old=e.now;
            e.now=e.trial;
        }
        for (size_t i=0; i<caps.size(); ++i) {
            outlets[i].previous=caps[i].storage;
            caps[i]=outlets[i].trial;
        }
        if (heart) {
            previousVolume=chamber.volume;
            chamber=trialChamber;
        }
    }

    Audit advance(double drive, bool chamberDrive) {
        require(chamberDrive==bool(heart) && std::isfinite(drive) &&
                (!heart || (drive>0. && drive<=heart->maximumElastance)),
                "invalid Reymond inflow or elastance command");
        prepare();
        for (int j=0; j<=16; ++j) {
            Audit a;
            if (assemble(drive,a)) {
                a.iterations=j;
                commit(a);
                return a;
            }
            if (j==16) break;
            correct();
        }
        throw std::runtime_error("Reymond Newton iteration did not converge");
    }
};

Network::Network(Settings s, std::vector<Vessel> v, int node, std::optional<Heart> h)
    : impl_(std::make_unique<Impl>(s,v,node,h)) {}
Network::~Network()=default;
Network::Network(Network&&) noexcept=default;
Network& Network::operator=(Network&&) noexcept=default;
std::span<const Station> Network::stations() const { return impl_->stations; }
std::span<const Sample> Network::samples() const { return impl_->samples; }
std::span<const Capacitor> Network::capacitors() const { return impl_->caps; }
std::optional<Chamber> Network::chamber() const {
    if (!impl_->heart) return {};
    return impl_->chamber;
}
size_t Network::nodeCount() const { return impl_->pressure.size(); }
Audit Network::advanceInflow(double q) { return impl_->advance(q,false); }
Audit Network::advanceHeart(double e) { return impl_->advance(e,true); }

} // namespace eon::cardio1d::reymond
