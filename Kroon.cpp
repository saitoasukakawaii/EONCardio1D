#include "eoncardio1d/Kroon.hpp"
#include "PressureAssembly.hpp"
#include "eoncardio1d/KroonMomentum.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <utility>

namespace eon::cardio1d::kroon {
namespace {
using std::size_t;
constexpr double pi=std::numbers::pi_v<double>;

bool positive(double v) { return std::isfinite(v) && v>0.; }

void require(bool ok, const char* what) {
    if (!ok) throw std::invalid_argument(what);
}

void maximum(double& x, double value) {
    if (!std::isfinite(value)) throw std::runtime_error("Kroon nonfinite residual");
    x=std::max(x,std::abs(value));
}

using Assembly=eon::cardio1d::detail::PressureAssembly;
} // namespace

Section::Section(const Parameters& p, double radius, double thickness, double young)
    : mu_(p.viscosity), p0_(p.p0), p1_(p.p1), p2_(p.p2), beta1_(p.beta1), beta2_(p.beta2) {
    require(positive(p.rho) && positive(p.viscosity) && positive(p.period)
            && p.poisson>=0. && p.poisson<1. && positive(radius) && positive(thickness)
            && positive(young), "Kroon invalid vessel or blood properties");
    require(std::isfinite(p0_) && std::isfinite(p1_) && positive(p2_) && positive(beta1_)
            && std::isfinite(beta2_) && beta2_>=0., "Kroon invalid wall law");
    a0_=pi*radius*radius;
    ca_=2.*(1.-p.poisson*p.poisson)*a0_*radius/(thickness*young);
    atan0_=std::atan((p0_-p1_)/p2_);
    const double alpha=std::sqrt(2.*a0_*p.rho/(p.period*mu_));
    require(positive(alpha) && positive(a0_) && positive(ca_), "Kroon invalid reference section");
    const double layer=std::min(1.,std::sqrt(2.)/alpha);
    x_=layer*(2.-layer);
    // delta = 2(x+(1-x)log(1-x))/x^2. Use the series near plug flow.
    if (x_==1.) delta_=2.;
    else if (x_<.01) {
        delta_=0.;
        for (int n=11; n>=2; --n) delta_=delta_*x_+2./(n*(n-1));
    } else delta_=2.*(x_+(1.-x_)*std::log1p(-x_))/(x_*x_);
    require(positive(x_) && x_<=1. && positive(delta_), "Kroon invalid velocity profile");
}

Geometry Section::evaluate(double p) const {
    const double u=(p-p1_)/p2_;
    const double a=a0_+ca_*(beta1_*(p-p0_)+beta2_*p2_*(std::atan(u)-atan0_));
    const double c=ca_*(beta1_+beta2_/(1.+u*u));
    if (!positive(a) || !positive(c) || !std::isfinite(p))
        throw std::domain_error("Kroon outside positive-area branch at "+std::to_string(p)+" Pa");
    return {a,c};
}

double Section::shear(double area, double q, double dpdx) const {
    require(positive(area) && std::isfinite(q) && std::isfinite(dpdx), "Kroon invalid shear inputs");
    const double radius=std::sqrt(area/pi);
    const double tau=-2.*mu_*q/(x_*radius*area)+.25*x_*radius*dpdx;
    if (!std::isfinite(tau)) throw std::domain_error("Kroon nonfinite shear");
    return tau;
}

struct Network::Impl {
    struct Endpoint {
        size_t node;
        Section wall;
        double compliance;
    };
    struct Flow { double l=0., r=0.; };
    struct Element {
        size_t station;
        double half;
        Flow old, now, next;
        // Integrated inertia and compliance, flow offset and mass history.
        double zl=0., zr=0., g=0., source=0., base=0., cl=0., cr=0., history=0.;
        double gl=0., gr=0.;
    };
    struct Terminal {
        size_t node;
        double gb, gd, storage, inverse, old, bias, next;
    };

    Settings settings;
    double k0;
    size_t inlet;
    Assembly system;
    std::vector<Assembly::Link> links;
    std::vector<Element> elements;
    std::vector<Endpoint> endpoints;
    std::vector<Station> stations;
    std::vector<Sample> samples;
    std::vector<double> oldArea, oldPressure, pressure, balances, iterate;
    std::vector<Geometry> trial;
    std::vector<Terminal> terminals;
    std::vector<Capacitor> caps;

    Impl(Settings s, const std::vector<Vessel>& vessels, int node) : settings(s) {
        const double initial=s.initialPressure;
        require(positive(s.dt) && std::isfinite(initial) && std::isfinite(s.venousPressure)
                && (s.mass==Mass::area || s.mass==Mass::pressure), "Kroon invalid settings");
        require(s.momentum==Momentum::lagged ||
                (s.momentum==Momentum::implicit && s.mass==Mass::area),
                "Kroon implicit momentum requires area mass");
        k0=1.5/s.dt;
        require(positive(k0) && node>=0 && !vessels.empty(), "Kroon invalid time step, inlet or network");
        std::map<int,size_t> nodes;
        std::map<int,size_t> degree;
        std::set<std::string> labels;
        std::set<int> loaded;
        size_t total=0;
        for (const auto& v : vessels) {
            require(v.start>=0 && v.end>=0 && v.start!=v.end
                    && !v.label.empty() && labels.insert(v.label).second, "Kroon invalid endpoints or label");
            require(positive(v.length) && positive(v.proximalRadius) && positive(v.distalRadius)
                    && v.elements>0 && v.elements<=200000-total, "Kroon invalid vessel size or element count");
            total+=v.elements;
            for (int id : {v.start,v.end}) {
                nodes.emplace(id,nodes.size());
                ++degree[id];
            }
            if (v.load) loaded.insert(v.end);
        }
        require(nodes.contains(node) && !loaded.empty() && !loaded.contains(node),
                "Kroon inlet or terminal load missing or misplaced");
        for (auto [id,d] : degree)
            require((id==node || (d==1)==loaded.contains(id)), "Kroon WK3 required at each non-inlet leaf only");
        inlet=nodes.at(node);
        size_t n=nodes.size();
        std::vector<std::vector<size_t>> adjacency(n);
        endpoints.reserve(total+vessels.size());
        elements.reserve(total);
        links.reserve(total);
        for (size_t i=0; i<vessels.size(); ++i) {
            const auto& v=vessels[i];
            const size_t a=nodes.at(v.start), b=nodes.at(v.end);
            adjacency[a].push_back(b);
            adjacency[b].push_back(a);
            const double half=.5*v.length/v.elements;
            require(positive(half), "Kroon unrepresentable element length");
            for (size_t j=0; j<=v.elements; ++j) {
                const double t=double(j)/v.elements;
                const double r=std::lerp(v.proximalRadius,v.distalRadius,t);
                const Section w(s.material,r,v.thickness,v.young);
                const size_t id=j==0 ? a : j==v.elements ? b : n++;
                Geometry g;
                try { g=w.evaluate(initial); }
                catch (const std::domain_error& ex) {
                    throw std::domain_error("initial pressure, "+v.label+" station "+std::to_string(j)+": "+ex.what());
                }
                if (j>0) {
                    links.push_back({endpoints.back().node,id,{}});
                    elements.push_back(Element{endpoints.size()-1,half,{},{},{}});
                }
                endpoints.push_back({id,w,g.compliance});
                stations.push_back({i,v.length*t});
                samples.push_back({initial,0.,g.area});
                oldArea.push_back(g.area);
                trial.push_back(g);
            }
            if (v.load) {
                const auto [z,r,c]=*v.load;
                require(positive(z) && positive(r) && positive(c), "Kroon requires positive WK3 Z, R, C");
                const double gb=1./z, gd=1./r, storage=k0*c, inv=1./(gb+gd+storage);
                require(positive(inv) && positive(storage) && positive(gb) && positive(gd),
                        "Kroon invalid WK3 coefficients");
                terminals.push_back({b,gb,gd,storage,inv,initial,0.,initial});
                caps.push_back({i,initial});
            }
        }
        std::vector<bool> reached(nodes.size());
        std::vector<size_t> todo{inlet};
        reached[inlet]=true;
        for (size_t i=0; i<todo.size(); ++i) {
            for (auto j : adjacency[todo[i]]) if (!reached[j]) {
                todo.push_back(j);
                reached[j]=true;
            }
        }
        require(todo.size()==nodes.size(), "Kroon disconnected network");
        pressure.assign(n,initial);
        oldPressure=pressure;
        balances.resize(n);
        system.prepare(n,links);
    }

    // Solve for increments from p^n. This preserves a stationary equilibrium
    // exactly, even when very small flows ride on a large reference pressure.
    void freeze() {
        const auto& m=settings.material;
        for (auto& e : elements) {
            if (settings.momentum==Momentum::implicit) {
                e.next=e.now;
                continue;
            }
            const auto j=e.station;
            const auto &l=samples[j], &r=samples[j+1];
            const auto &wl=endpoints[j].wall, &wr=endpoints[j+1].wall;
            const double il=m.rho/l.area, ir=m.rho/r.area;
            e.zl=k0*il*e.half;
            e.zr=k0*ir*e.half;
            e.g=1./(e.zl+e.zr);
            e.gl=e.g;
            e.gr=-e.g;
            const double dp=r.p-l.p;
            const double fluxJump=wr.momentumFactor()*e.now.r*e.now.r/r.area
                                 -wl.momentumFactor()*e.now.l*e.now.l/l.area;
            // Trapezoidal integral of 2*tau/a - (rho/A)*d(delta*q^2/A)/dz.
            // Each gradient is constant on its own two-node element.
            const double shear=-4.*pi*m.viscosity*e.half*
                (e.now.l/(wl.boundaryFraction()*l.area*l.area)
                +e.now.r/(wr.boundaryFraction()*r.area*r.area))
                +.25*(wl.boundaryFraction()+wr.boundaryFraction())*dp;
            e.source=shear-.5*(il+ir)*fluxJump;
            const double barL=e.now.l+(e.now.l-e.old.l)/3.;
            const double barR=e.now.r+(e.now.r-e.old.r)/3.;
            e.base=e.g*(e.zl*barL+e.zr*barR+e.source-dp);
            if (!positive(e.g) || !std::isfinite(e.base))
                throw std::runtime_error("Kroon invalid element inertia or source");
        }
        for (size_t i=0; i<terminals.size(); ++i) {
            auto& t=terminals[i];
            const double pc=caps[i].pressure;
            t.bias=t.storage*((pc-t.old)/3.)-t.gd*(pc-settings.venousPressure);
        }
    }

    detail::MomentumRow momentum(const Element& e, double dp, Flow q) const {
        const size_t j=e.station;
        const auto derivative=[&](double value, double now, double old) {
            return k0*((value-now)-(now-old)/3.);
        };
        return detail::momentumRow(settings.material,e.half,k0,dp,
             {endpoints[j].wall,trial[j],q.l,derivative(q.l,e.now.l,e.old.l)},
             {endpoints[j+1].wall,trial[j+1],q.r,derivative(q.r,e.now.r,e.old.r)});
    }

    // Condense the two tangents into the same pressure-only system used by
    // Eq. 14. All pressure increments are relative to the accepted history.
    void linearize(Element& e, double dl, double dr) {
        const double dp=samples[e.station+1].p-samples[e.station].p;
        const auto row=momentum(e,dp+(dr-dl),e.next);
        e.zl=row.qL;
        e.zr=row.qR;
        e.g=1./(e.zl+e.zr);
        e.gl=-row.pL*e.g;
        e.gr=-row.pR*e.g;
        e.base=e.g*(e.zl*e.next.l+e.zr*e.next.r+row.pL*dl+row.pR*dr-row.residual);
        if (!positive(e.g) || !std::isfinite(e.base))
            throw std::runtime_error("Kroon singular implicit momentum tangent");
    }

    void assemble(double inflow, bool first) {
        if (!first) iterate=system.rhs;
        system.clear();
        auto& b=system.rhs;
        b[inlet]=inflow;
        for (size_t i=0; i<elements.size(); ++i) {
            auto& e=elements[i];
            const auto& [l,r,slots]=links[i];
            const size_t j=e.station;
            const double scale=e.half*k0;
            if (settings.mass==Mass::pressure) {
                e.cl=scale*endpoints[j].compliance;
                e.cr=scale*endpoints[j+1].compliance;
                e.history=(e.cl*(pressure[l]-oldPressure[l])+e.cr*(pressure[r]-oldPressure[r]))/3.;
            } else {
                // Newton tangent of BDF2(A). A failed previous attempt may
                // have left invalid trial values, so restore the first iterate.
                const auto history=[&](size_t v, size_t id, double& c) {
                    const double a=samples[v].area;
                    c=scale*(first ? endpoints[v].compliance : trial[v].compliance);
                    const double correction=first ? 0. :
                        c*iterate[id]+scale*(a-trial[v].area);
                    return scale*((a-oldArea[v])/3.)+correction;
                };
                e.history=history(j,l,e.cl)+history(j+1,r,e.cr);
                if (settings.momentum==Momentum::implicit) {
                    if (first) {
                        trial[j]={samples[j].area,endpoints[j].compliance};
                        trial[j+1]={samples[j+1].area,endpoints[j+1].compliance};
                    }
                    linearize(e,first ? 0. : iterate[l],first ? 0. : iterate[r]);
                }
            }
            const double wl=e.zr*e.g, wr=e.zl*e.g;
            system.add(slots,e.gl+wl*e.cl,e.gr+wl*e.cr,-e.gl+wr*e.cl,-e.gr+wr*e.cr);
            b[l]+=wl*e.history-e.base;
            b[r]+=wr*e.history+e.base;
        }
        for (size_t i=0; i<terminals.size(); ++i) {
            const auto& t=terminals[i];
            const double y=t.storage+t.gd, factor=t.gb*t.inverse;
            system.diagonal(t.node,factor*y);
            b[t.node]+=factor*(t.bias-y*(pressure[t.node]-caps[i].pressure));
        }
    }

    bool recover(double inflow, Audit& a) {
        const auto& d=system.rhs;
        std::fill(balances.begin(),balances.end(),0.);
        balances[inlet]=-inflow;
        a.minimumAreaRatio=std::numeric_limits<double>::infinity();
        for (size_t j=0; j<endpoints.size(); ++j) {
            const auto& v=endpoints[j];
            trial[j]=v.wall.evaluate(pressure[v.node]+d[v.node]);
            a.minimumAreaRatio=std::min(a.minimumAreaRatio,trial[j].area/v.wall.referenceArea());
        }
        double inventory=-inflow;
        bool converged=true;
        for (size_t i=0; i<elements.size(); ++i) {
            auto& e=elements[i];
            const auto& [l,r,slots]=links[i];
            const auto j=e.station;
            const double s=e.cl*d[l]+e.cr*d[r]-e.history;
            const double q=settings.momentum==Momentum::implicit
                         ? e.base+e.gl*d[l]+e.gr*d[r] : e.base+e.g*(d[l]-d[r]);
            e.next={q+(e.zr*e.g)*s,q-(e.zl*e.g)*s};
            balances[l]+=e.next.l;
            balances[r]-=e.next.r;
            const auto change=[&](size_t v) {
                return (trial[v].area-samples[v].area)-(samples[v].area-oldArea[v])/3.;
            };
            const double storage=k0*e.half*(change(j)+change(j+1));
            const double discharge=e.next.l-e.next.r;
            inventory+=storage;
            const double residual=(settings.mass==Mass::pressure ? s : storage)-discharge;
            maximum(a.mass,residual);
            if (settings.mass==Mass::area &&
                std::abs(residual)>2e-18+2e-11*(std::abs(e.next.l)+std::abs(e.next.r)))
                converged=false;
            if (settings.momentum==Momentum::implicit) {
                const double dp=(pressure[r]-pressure[l])+(d[r]-d[l]);
                const double error=momentum(e,dp,e.next).residual;
                maximum(a.momentum,error);
                if (std::abs(error)>2.e-10+2.e-12*std::abs(dp)) converged=false;
            } else maximum(a.momentum,
                e.zl*((e.next.l-e.now.l)-(e.now.l-e.old.l)/3.)+
                e.zr*((e.next.r-e.now.r)-(e.now.r-e.old.r)/3.)+
                (pressure[r]-pressure[l])+(d[r]-d[l])-e.source);
        }
        for (size_t i=0; i<terminals.size(); ++i) {
            auto& t=terminals[i];
            const double pc=caps[i].pressure;
            const double dp=(pressure[t.node]-pc)+d[t.node];
            const double dc=(t.gb*dp+t.bias)*t.inverse;
            t.next=pc+dc;
            const double proximal=t.gb*(dp-dc);
            const double distal=t.gd*(t.next-settings.venousPressure);
            const double storage=t.storage*((t.next-pc)-(pc-t.old)/3.);
            balances[t.node]+=proximal;
            maximum(a.load,proximal-distal-storage);
            inventory+=storage+distal;
            a.distalFlow+=distal;
        }
        for (double balance : balances) maximum(a.junction,balance);
        a.inventoryRate=inventory;
        if (!std::isfinite(inventory) || !std::isfinite(a.distalFlow) || !positive(a.minimumAreaRatio))
            throw std::runtime_error("Kroon invalid volume or discharge");
        return converged;
    }

    void commit() {
        for (size_t i=0; i<pressure.size(); ++i) {
            oldPressure[i]=pressure[i];
            pressure[i]+=system.rhs[i];
        }
        for (size_t j=0; j<samples.size(); ++j) {
            oldArea[j]=samples[j].area;
            samples[j].area=trial[j].area;
            samples[j].p=pressure[endpoints[j].node];
            endpoints[j].compliance=trial[j].compliance;
        }
        for (auto& e : elements) {
            e.old=e.now;
            e.now=e.next;
            samples[e.station].q=e.now.l;
            samples[e.station+1].q=e.now.r;
        }
        for (size_t i=0; i<terminals.size(); ++i) {
            auto& t=terminals[i];
            t.old=caps[i].pressure;
            caps[i].pressure=t.next;
        }
    }

    Audit advance(double inflow) {
        require(std::isfinite(inflow),"Kroon nonfinite inflow");
        freeze();
        for (int pass=1; pass<=12; ++pass) {
            assemble(inflow,pass==1);
            system.solve();
            Audit audit;
            audit.iterations=pass;
            if (recover(inflow,audit)) {
                commit();
                return audit;
            }
        }
        throw std::runtime_error("Kroon BDF2 area iteration did not converge");
    }
};

Network::Network(Settings s, std::vector<Vessel> v, int inlet)
    : impl_(std::make_unique<Impl>(s,v,inlet)) {}
Network::~Network()=default;
Network::Network(Network&&) noexcept=default;
Network& Network::operator=(Network&&) noexcept=default;
std::span<const Station> Network::stations() const { return impl_->stations; }
std::span<const Sample> Network::samples() const { return impl_->samples; }
std::span<const Capacitor> Network::capacitors() const { return impl_->caps; }
std::size_t Network::nodeCount() const { return impl_->pressure.size(); }
Audit Network::advance(double q) { return impl_->advance(q); }

} // namespace eon::cardio1d::kroon
